"""Sequential sampling engine: pilot ``B0`` -> budget ``B`` (spec §6).

>>> import numpy as np
>>> from agrisoilactive import FieldGrid, make_scenario, ActiveLearner
>>> grid = FieldGrid(20, 10)
>>> real = make_scenario("hotspot", grid).simulate(np.random.default_rng(0))
>>> res = ActiveLearner("ok", "imse", budget=20, pilot_size=10).run(real, np.random.default_rng(1))
>>> len(res.order)
20
"""

from __future__ import annotations

import time
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np

from .acquisition import Acquisition, get_acquisition
from .baselines import get_design, maximin
from .field import FieldGrid, FieldRealization, FloatArray, IntArray
from .surrogates import FitInfo, Surrogate, make_surrogate

__all__ = ["ActiveLearner", "ActiveResult", "Checkpoint", "StepLog", "fit_and_predict"]


@dataclass
class StepLog:
    """Diagnostics for one acquisition step."""

    step: int
    n_before: int
    selected: list[int]
    fit_seconds: float
    acq_seconds: float
    converged: bool
    fit_failed: bool
    fallback: bool
    message: str


@dataclass
class Checkpoint:
    """Prediction of the full field after ``n`` samples."""

    n: int
    mean: FloatArray
    sd: FloatArray
    fit_info: FitInfo
    failed: bool
    sampled: IntArray


@dataclass
class ActiveResult:
    """Outcome of :meth:`ActiveLearner.run`."""

    order: IntArray
    pilot_size: int
    steps: list[StepLog]
    checkpoints: dict[int, Checkpoint]
    history: list[dict[str, Any]] = field(default_factory=list)

    @property
    def n_fit_failures(self) -> int:
        return sum(s.fit_failed for s in self.steps)

    @property
    def n_fallbacks(self) -> int:
        return sum(s.fallback for s in self.steps)

    def steps_table(self) -> list[dict[str, Any]]:
        return [asdict(s) for s in self.steps]


def fit_and_predict(
    surrogate: Surrogate, grid: FieldGrid, idx: IntArray, y: FloatArray
) -> tuple[FloatArray, FloatArray, FitInfo, bool]:
    """Fit on ``(coords[idx], y)`` and predict the full grid; failures are returned, not raised."""
    try:
        surrogate.fit(grid.coords[idx], y)
        mean, sd = surrogate.predict(grid.coords, return_std=True)
        if not (np.all(np.isfinite(mean)) and np.all(np.isfinite(sd))):
            raise FloatingPointError("non-finite predictions")
        return mean, sd, surrogate.fit_info, False
    except Exception as exc:
        info = FitInfo(converged=False, fallback=True, message=f"{type(exc).__name__}: {exc}")
        nan = np.full(grid.n, np.nan)
        return nan, nan.copy(), info, True


class ActiveLearner:
    """Pilot design followed by sequential (batch-``q``) acquisition until budget ``B``.

    Parameters
    ----------
    surrogate:
        A :class:`Surrogate` instance (re-used across steps, enabling warm starts) or a
        short name accepted by :func:`make_surrogate`.
    acquisition:
        An :class:`Acquisition` or a name accepted by :func:`get_acquisition`.
    budget:
        Total number of samples ``B`` (pilot included).
    pilot_size:
        ``B0``; the pilot is drawn with ``pilot_design`` unless given to :meth:`run`.
    batch_size:
        ``q`` points per step; the last batch is truncated so ``|D| = B`` exactly.
    checkpoints:
        Sample sizes at which full-field predictions are stored (``B`` always included).
    record_history:
        Keep per-step mean/sd/acquisition maps (for animations).
    """

    def __init__(
        self,
        surrogate: Surrogate | str,
        acquisition: Acquisition | str,
        budget: int,
        pilot_size: int = 10,
        batch_size: int = 1,
        pilot_design: str = "maximin",
        checkpoints: tuple[int, ...] | list[int] | None = None,
        record_history: bool = False,
        random_state: int | None = None,
    ) -> None:
        if not 0 < pilot_size <= budget:
            raise ValueError("need 0 < pilot_size <= budget")
        if batch_size < 1:
            raise ValueError("batch_size must be >= 1")
        self._surrogate_spec = surrogate
        self.random_state = random_state
        self.acquisition = (
            get_acquisition(acquisition) if isinstance(acquisition, str) else acquisition
        )
        self.budget, self.pilot_size, self.batch_size = budget, pilot_size, batch_size
        self.pilot_design = pilot_design
        cps = set(checkpoints or ()) | {budget}
        if any(c < pilot_size or c > budget for c in cps):
            raise ValueError("checkpoints must lie in [pilot_size, budget]")
        self.checkpoints = sorted(cps)
        self.record_history = record_history

    def _make_surrogate(self, grid: FieldGrid) -> Surrogate:
        if isinstance(self._surrogate_spec, Surrogate):
            return self._surrogate_spec
        ex, ey = grid.extent
        return make_surrogate(
            self._surrogate_spec, domain=((0.0, ex), (0.0, ey)), random_state=self.random_state
        )

    def run(
        self,
        realization: FieldRealization,
        rng: np.random.Generator,
        pilot: IntArray | None = None,
    ) -> ActiveResult:
        grid = realization.grid
        if self.budget > grid.n:
            raise ValueError("budget exceeds the number of plots")
        surrogate = self._make_surrogate(grid)
        if pilot is None:
            pilot = get_design(self.pilot_design)(grid, self.pilot_size, rng)
        pilot = np.asarray(pilot, dtype=np.int64)
        if len(pilot) != self.pilot_size or len(np.unique(pilot)) != len(pilot):
            raise ValueError("pilot must contain pilot_size unique plots")
        order: list[int] = [int(i) for i in pilot]
        in_D = np.zeros(grid.n, dtype=bool)
        in_D[pilot] = True
        steps: list[StepLog] = []
        cps: dict[int, Checkpoint] = {}
        history: list[dict[str, Any]] = []
        step = 0
        while True:
            n = len(order)
            idx = np.asarray(order, dtype=np.int64)
            t0 = time.perf_counter()
            mean, sd, info, failed = fit_and_predict(surrogate, grid, idx, realization.observe(idx))
            t_fit = time.perf_counter() - t0
            if n in self.checkpoints:
                cps[n] = Checkpoint(n, mean, sd, info, failed, idx.copy())
            if n >= self.budget:
                break
            next_cp = min(c for c in self.checkpoints if c > n)
            q = min(self.batch_size, self.budget - n, next_cp - n)
            t1 = time.perf_counter()
            scores: FloatArray = np.full(grid.n, np.nan)
            fallback = failed
            if not failed:
                try:
                    res = self.acquisition.select(surrogate, grid, idx, q, rng)
                    new, scores = res.indices, res.scores
                except Exception as exc:  # acquisition failure -> recorded fallback
                    fallback, info = (
                        True,
                        FitInfo(
                            converged=info.converged,
                            fallback=True,
                            message=f"acquisition {type(exc).__name__}: {exc}",
                        ),
                    )
            if fallback:
                new = maximin(grid, q, rng, exclude=idx)
            t_acq = time.perf_counter() - t1
            new = np.asarray(new, dtype=np.int64)
            if len(new) != q or len(np.unique(new)) != q or np.any(in_D[new]):
                raise RuntimeError("acquisition returned duplicate or already-sampled plots")
            if self.record_history:
                history.append(
                    {
                        "step": step,
                        "n": n,
                        "mean": mean,
                        "sd": sd,
                        "scores": scores,
                        "selected": new.tolist(),
                        "sampled": idx,
                    }
                )
            in_D[new] = True
            order.extend(int(i) for i in new)
            steps.append(
                StepLog(
                    step,
                    n,
                    new.tolist(),
                    t_fit,
                    t_acq,
                    info.converged,
                    failed,
                    fallback,
                    info.message,
                )
            )
            step += 1
        assert len(order) == self.budget == len(set(order))
        return ActiveResult(np.asarray(order, dtype=np.int64), len(pilot), steps, cps, history)
