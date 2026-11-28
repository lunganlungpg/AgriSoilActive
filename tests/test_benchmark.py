"""Milestone 5: reproducibility and null calibration (spec V14, V15)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from agrisoilactive.baselines import simple_random
from agrisoilactive.benchmark import (
    BenchmarkConfig,
    MethodSpec,
    quick_methods,
    run_benchmark,
    stream,
)
from agrisoilactive.field import FieldGrid, make_scenario
from agrisoilactive.metrics import coverage, mcse_mean
from agrisoilactive.surrogates import Kriging


def _small_cfg(**kw) -> BenchmarkConfig:
    base = dict(
        n_rows=8,
        n_cols=6,
        scenarios=("hotspot", "linear_gradient"),
        budgets=(14, 18),
        methods=[
            *quick_methods(),
            MethodSpec("AL-QBC+RF(q=2)", "active", "qbc", "rf", 2, (("n_estimators", 30),)),
        ],
        n_reps=3,
        pilot_size=8,
        seed=7,
    )
    base.update(kw)
    return BenchmarkConfig(**base)


def test_stream_independence_and_determinism() -> None:
    a = stream(1, 0, "x").normal(size=5)
    assert np.array_equal(a, stream(1, 0, "x").normal(size=5))
    assert not np.array_equal(a, stream(1, 1, "x").normal(size=5))
    assert not np.array_equal(a, stream(1, 0, "y").normal(size=5))


def test_parallel_reproducible() -> None:
    cfg = _small_cfg()
    d1 = run_benchmark(cfg, n_jobs=1)
    d2 = run_benchmark(cfg, n_jobs=2)
    cols = [c for c in d1.columns if not c.startswith("runtime")]
    pd.testing.assert_frame_equal(d1[cols], d2[cols])
    assert len(d1) == 2 * 3 * 5 * 2
    # task order does not matter either
    d3 = run_benchmark(cfg, n_jobs=1, reps=[2, 0, 1])
    pd.testing.assert_frame_equal(d1[cols], d3[cols])


def test_crn_shared_pilot_and_nested_budgets() -> None:
    cfg = _small_cfg(n_reps=1, scenarios=("hotspot",), evaluate_downstream=False)
    df = run_benchmark(cfg)
    assert {"rmse", "coverage95", "crps", "n_fit_failures", "fit_failed"} <= set(df.columns)
    assert df["fit_failed"].sum() == 0
    assert (df[df.kind == "active"]["n_steps"] > 0).all()
    # adding a method does not change other methods' results (independent named streams)
    cfg2 = _small_cfg(
        n_reps=1, scenarios=("hotspot",), evaluate_downstream=False, methods=quick_methods()[:2]
    )
    df2 = run_benchmark(cfg2)
    a = df[df.method.isin(df2.method.unique())].reset_index(drop=True)
    pd.testing.assert_series_equal(a["rmse"], df2["rmse"])


def test_config_serialisable() -> None:
    d = _small_cfg().to_dict()
    assert d["methods"][0]["name"] == "SRS+OK"
    with pytest.raises(ValueError):
        MethodSpec("x", "magic", "srs", "ok")


def test_null_calibration() -> None:
    """Under a true stationary GP, 95% intervals cover ~95% of the latent field."""
    grid = FieldGrid(15, 10)
    scen = make_scenario("homogeneous", grid, sigma_lab=0.3)
    true = {"range": scen.covariance.range_, "sill": scen.covariance.sill, "nugget": 0.09}
    cov_known, cov_est = [], []
    for r in range(60):
        real = scen.simulate(stream(99, r, "field"))
        idx = simple_random(grid, 40, stream(99, r, "design"))
        S, y = grid.coords[idx], real.observe(idx)
        mk = Kriging(nugget=0.09, params=true).fit(S, y)
        m, s = mk.predict(grid.coords, return_std=True)
        cov_known.append(coverage(real.Z, m, s))
        me = Kriging(random_state=r).fit(S, y)
        m, s = me.predict(grid.coords, return_std=True)
        cov_est.append(coverage(real.Z, m, s))
    ck, ce = np.mean(cov_known), np.mean(cov_est)
    assert abs(ck - 0.95) < 3 * mcse_mean(cov_known) + 0.01, ck
    # plug-in REML ignores hyper-parameter uncertainty -> allow mild under-coverage
    assert 0.87 < ce < 0.98, ce
