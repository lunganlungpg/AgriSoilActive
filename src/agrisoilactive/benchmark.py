"""Reproducible, parallel Monte Carlo benchmark runner (spec §8).

Random streams are derived from integer tuples via ``numpy.random.SeedSequence``
so results are identical for any number of workers and any task order.
All methods in a replicate share the same field, noise, pilot and trial
randomisations (common random numbers).

>>> from agrisoilactive.benchmark import BenchmarkConfig, run_benchmark, default_methods
>>> cfg = BenchmarkConfig(n_reps=2, budgets=(15,), scenarios=("hotspot",),
...                       methods=default_methods()[:2], n_rows=8, n_cols=6)
>>> df = run_benchmark(cfg, n_jobs=1)  # doctest: +SKIP
"""

from __future__ import annotations

import time
import zlib
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from .active_loop import ActiveLearner, fit_and_predict
from .baselines import get_design
from .downstream import TrialConfig, evaluate_downstream
from .field import FieldGrid, FieldRealization, make_scenario
from .metrics import field_metrics
from .surrogates import make_surrogate

__all__ = [
    "BenchmarkConfig",
    "MethodSpec",
    "default_methods",
    "quick_methods",
    "run_benchmark",
    "run_replicate",
    "stream",
]


def _h(text: str) -> int:
    return zlib.crc32(text.encode("utf-8"))


def stream(seed: int, *parts: int | str) -> np.random.Generator:
    """Independent generator for a tuple of integers/strings (strings hashed by crc32)."""
    ent = [int(seed)] + [p if isinstance(p, int) else _h(p) for p in parts]
    return np.random.default_rng(np.random.SeedSequence(ent))


@dataclass(frozen=True)
class MethodSpec:
    """One sampling strategy x surrogate combination.

    ``kind="static"``: ``strategy`` is a design name (``srs``, ``maximin``, ...).
    ``kind="active"``: ``strategy`` is an acquisition name (``imse``, ``qbc``, ...).
    """

    name: str
    kind: str
    strategy: str
    surrogate: str
    batch_size: int = 1
    surrogate_kwargs: tuple[tuple[str, Any], ...] = ()
    design_kwargs: tuple[tuple[str, Any], ...] = ()

    def __post_init__(self) -> None:
        if self.kind not in ("static", "active"):
            raise ValueError("kind must be 'static' or 'active'")


def quick_methods() -> list[MethodSpec]:
    """A small, fast set used in examples and tests."""
    return [
        MethodSpec("SRS+OK", "static", "srs", "ok"),
        MethodSpec("Maximin+OK", "static", "maximin", "ok"),
        MethodSpec("AL-IMSE+OK", "active", "imse", "ok"),
        MethodSpec("AL-Var+OK", "active", "variance", "ok"),
    ]


def default_methods() -> list[MethodSpec]:
    """Methods of the main benchmarking study (Milestone 6)."""
    labels = {
        "srs": "SRS",
        "systematic": "Systematic",
        "stratified": "Stratified",
        "maximin": "Maximin",
        "lhs": "LHS",
    }
    m = [MethodSpec(f"{lab}+OK", "static", d, "ok") for d, lab in labels.items()]
    m += [
        MethodSpec("Maximin+UK", "static", "maximin", "uk"),
        MethodSpec("Maximin+PSpline", "static", "maximin", "pspline"),
        MethodSpec("Maximin+RF", "static", "maximin", "rf"),
        MethodSpec("Maximin+GBM", "static", "maximin", "gbm"),
        MethodSpec("AL-Var+OK", "active", "variance", "ok"),
        MethodSpec("AL-IMSE+OK", "active", "imse", "ok"),
        MethodSpec("AL-MI+OK", "active", "mi", "ok"),
        MethodSpec("AL-Hybrid+OK", "active", "hybrid", "ok"),
        MethodSpec("AL-IMSE+OK(q=5)", "active", "imse", "ok", batch_size=5),
        MethodSpec("AL-IMSE+PSpline", "active", "imse", "pspline"),
        MethodSpec("AL-QBC+RF(q=5)", "active", "qbc", "rf", batch_size=5),
        MethodSpec("AL-QBC+GBM(q=5)", "active", "qbc", "gbm", batch_size=5),
    ]
    return m


@dataclass
class BenchmarkConfig:
    """Full description of a Monte Carlo study (serialisable with :func:`dataclasses.asdict`)."""

    n_rows: int = 20
    n_cols: int = 10
    scenarios: tuple[str, ...] = ("linear_gradient", "hotspot", "anisotropic_matern")
    budgets: tuple[int, ...] = (20, 35, 50)
    methods: list[MethodSpec] = field(default_factory=default_methods)
    n_reps: int = 200
    pilot_size: int = 10
    pilot_design: str = "maximin"
    sigma_lab: float = 0.5
    seed: int = 20260101
    trial: TrialConfig = field(default_factory=TrialConfig)
    evaluate_downstream: bool = True

    @property
    def grid(self) -> FieldGrid:
        return FieldGrid(self.n_rows, self.n_cols)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["methods"] = [asdict(m) for m in self.methods]
        return d


def _domain(grid: FieldGrid) -> tuple[tuple[float, float], tuple[float, float]]:
    ex, ey = grid.extent
    return ((0.0, ex), (0.0, ey))


def _record(
    cfg: BenchmarkConfig,
    real: FieldRealization,
    scenario: str,
    rep: int,
    spec: MethodSpec,
    budget: int,
    mean: np.ndarray,
    sd: np.ndarray,
    extra: dict[str, Any],
) -> dict[str, Any]:
    rec: dict[str, Any] = {
        "scenario": scenario,
        "rep": rep,
        "method": spec.name,
        "kind": spec.kind,
        "strategy": spec.strategy,
        "surrogate": spec.surrogate,
        "batch_size": spec.batch_size,
        "budget": budget,
    }
    rec.update(field_metrics(real.Z, mean, sd))
    if cfg.evaluate_downstream:
        rec.update(
            evaluate_downstream(
                real.Z, mean, real.grid, stream(cfg.seed, rep, scenario, "trial"), cfg.trial
            )
        )
    rec.update(extra)
    return rec


def run_replicate(cfg: BenchmarkConfig, scenario: str, rep: int) -> list[dict[str, Any]]:
    """All methods and budgets for one (scenario, replicate) pair."""
    from threadpoolctl import threadpool_limits

    with threadpool_limits(1):
        return _run_replicate(cfg, scenario, rep)


def _run_replicate(cfg: BenchmarkConfig, scenario: str, rep: int) -> list[dict[str, Any]]:
    grid = cfg.grid
    scen = make_scenario(scenario, grid, sigma_lab=cfg.sigma_lab)
    real = scen.simulate(stream(cfg.seed, rep, scenario, "field"))
    pilot = get_design(cfg.pilot_design)(
        grid, cfg.pilot_size, stream(cfg.seed, rep, scenario, "pilot")
    )
    out: list[dict[str, Any]] = []
    for spec in cfg.methods:
        kw = dict(spec.surrogate_kwargs)
        if spec.kind == "static":
            for B in cfg.budgets:
                rng = stream(cfg.seed, rep, scenario, spec.name, B)
                t0 = time.perf_counter()
                idx = get_design(spec.strategy)(grid, B, rng, **dict(spec.design_kwargs))
                sur = make_surrogate(
                    spec.surrogate, _domain(grid), int(rng.integers(2**31 - 1)), **kw
                )
                mean, sd, info, failed = fit_and_predict(sur, grid, idx, real.observe(idx))
                extra = {
                    "fit_failed": failed,
                    "converged": info.converged,
                    "fallback": info.fallback,
                    "at_bound": info.at_bound,
                    "n_fit_failures": int(failed),
                    "n_steps": 0,
                    "runtime_total": time.perf_counter() - t0,
                    "runtime_per_step": np.nan,
                    "fit_message": info.message,
                }
                out.append(_record(cfg, real, scenario, rep, spec, B, mean, sd, extra))
        else:
            rng = stream(cfg.seed, rep, scenario, spec.name, max(cfg.budgets))
            sur = make_surrogate(spec.surrogate, _domain(grid), int(rng.integers(2**31 - 1)), **kw)
            learner = ActiveLearner(
                sur,
                spec.strategy,
                budget=max(cfg.budgets),
                pilot_size=cfg.pilot_size,
                batch_size=spec.batch_size,
                checkpoints=cfg.budgets,
            )
            t0 = time.perf_counter()
            res = learner.run(real, rng, pilot=pilot)
            total = time.perf_counter() - t0
            for B in cfg.budgets:
                cp = res.checkpoints[B]
                steps = [s for s in res.steps if s.n_before < B]
                extra = {
                    "fit_failed": cp.failed,
                    "converged": cp.fit_info.converged,
                    "fallback": cp.fit_info.fallback,
                    "at_bound": cp.fit_info.at_bound,
                    "n_fit_failures": sum(s.fit_failed for s in steps) + int(cp.failed),
                    "n_nonconverged": sum(not s.converged for s in steps),
                    "n_fallback_steps": sum(s.fallback for s in steps),
                    "n_steps": len(steps),
                    "runtime_total": total,
                    "runtime_per_step": float(
                        np.mean([s.fit_seconds + s.acq_seconds for s in steps])
                    )
                    if steps
                    else np.nan,
                    "fit_message": cp.fit_info.message,
                }
                out.append(_record(cfg, real, scenario, rep, spec, B, cp.mean, cp.sd, extra))
    return out


def run_benchmark(
    cfg: BenchmarkConfig,
    n_jobs: int = 1,
    progress: Callable[[int, int], None] | None = None,
    reps: Sequence[int] | None = None,
) -> pd.DataFrame:
    """Run the full study; returns one row per (scenario, rep, method, budget).

    Output is sorted so that it does not depend on ``n_jobs`` or scheduling.
    """
    reps = list(range(cfg.n_reps)) if reps is None else list(reps)
    tasks = [(s, r) for s in cfg.scenarios for r in reps]
    if n_jobs == 1:
        results = []
        for i, (s, r) in enumerate(tasks):
            results.append(run_replicate(cfg, s, r))
            if progress:
                progress(i + 1, len(tasks))
    else:
        results = Parallel(n_jobs=n_jobs, backend="loky", batch_size=1)(
            delayed(run_replicate)(cfg, s, r) for s, r in tasks
        )
    df = pd.DataFrame([rec for chunk in results for rec in chunk])
    order = {m.name: i for i, m in enumerate(cfg.methods)}
    df["_m"] = df["method"].map(order)
    df = df.sort_values(["scenario", "budget", "_m", "rep"]).drop(columns="_m")
    return df.reset_index(drop=True)
