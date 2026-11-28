"""Milestone 5: metrics, MCSE and downstream utility (spec V12, V13, V16)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import integrate
from scipy.stats import norm

from agrisoilactive.downstream import (
    TrialConfig,
    evaluate_downstream,
    fisher_re_correction,
    geometric_blocks,
    rank_blocks,
    residual_ms,
)
from agrisoilactive.field import FieldGrid, make_scenario
from agrisoilactive.metrics import (
    METRIC_NAMES,
    bias,
    coverage,
    crps_gaussian,
    field_metrics,
    hotspot_f1,
    interval_width,
    mae,
    mcse_mean,
    mcse_paired_diff,
    mcse_ratio,
    paired_comparison,
    r2,
    rmse,
    summarize,
)


def test_basic_metrics() -> None:
    t = np.array([1.0, 2.0, 3.0, 4.0])
    p = np.array([1.0, 2.0, 3.0, 6.0])
    assert rmse(t, p) == pytest.approx(1.0)
    assert mae(t, p) == pytest.approx(0.5)
    assert bias(t, p) == pytest.approx(0.5)
    assert r2(t, t) == 1.0
    assert r2(t, p) == pytest.approx(1 - 4 / 5)
    assert np.isnan(r2(np.ones(3), np.ones(3)))


def test_hotspot_f1() -> None:
    t = np.arange(100.0)
    assert hotspot_f1(t, t) == 1.0
    assert hotspot_f1(t, -t) == 0.0
    assert hotspot_f1(t, t + 5.0) == 1.0  # invariant to shifts


def test_coverage_and_width() -> None:
    rng = np.random.default_rng(0)
    m = rng.normal(size=200_000)
    assert coverage(m + rng.normal(size=m.size), m, np.ones(m.size)) == pytest.approx(
        0.95, abs=0.003
    )
    assert interval_width(np.ones(5)) == pytest.approx(2 * 1.959964, rel=1e-5)


@pytest.mark.parametrize(("x", "mu", "s"), [(0.0, 0.0, 1.0), (1.3, -0.4, 0.7), (-2.0, 1.0, 2.5)])
def test_crps_numeric(x: float, mu: float, s: float) -> None:
    f = lambda z: (norm.cdf(z, mu, s) - (z >= x)) ** 2  # noqa: E731
    num = integrate.quad(f, -np.inf, x, limit=200)[0] + integrate.quad(f, x, np.inf, limit=200)[0]
    assert crps_gaussian(np.array([x]), np.array([mu]), np.array([s]))[0] == pytest.approx(
        num, rel=1e-6
    )


def test_crps_zero_sd_is_absolute_error() -> None:
    assert crps_gaussian(np.array([3.0]), np.array([1.0]), np.array([0.0]))[0] == 2.0


def test_field_metrics_nan_on_failure() -> None:
    out = field_metrics(np.ones(4), np.full(4, np.nan), np.ones(4))
    assert set(out) == set(METRIC_NAMES) and all(np.isnan(v) for v in out.values())


def test_mcse_mean_matches_bootstrap() -> None:
    rng = np.random.default_rng(1)
    x = rng.gamma(2.0, size=400)
    boot = [rng.choice(x, x.size).mean() for _ in range(4000)]
    assert mcse_mean(x) == pytest.approx(np.std(boot), rel=0.08)
    assert np.isnan(mcse_mean([1.0]))
    assert mcse_mean([1.0, np.nan, 3.0]) == pytest.approx(1.0)


def test_mcse_paired_and_ratio_match_bootstrap() -> None:
    rng = np.random.default_rng(2)
    common = rng.normal(5, 1, 500)
    a = common + rng.normal(0, 0.2, 500)
    b = common + 0.1 + rng.normal(0, 0.2, 500)
    # CRN pairing makes the paired MCSE much smaller than the unpaired one
    assert mcse_paired_diff(a, b) < 0.3 * np.hypot(mcse_mean(a), mcse_mean(b))
    idx = [rng.integers(0, 500, 500) for _ in range(3000)]
    boot_d = [np.mean(a[i] - b[i]) for i in idx]
    boot_r = [a[i].mean() / b[i].mean() for i in idx]
    assert mcse_paired_diff(a, b) == pytest.approx(np.std(boot_d), rel=0.08)
    assert mcse_ratio(a, b) == pytest.approx(np.std(boot_r), rel=0.08)


def test_summarize_counts_failures() -> None:
    df = pd.DataFrame({"m": ["a", "a", "a", "b"], "x": [1.0, np.nan, 3.0, 2.0]})
    s = summarize(df, ["m"], ["x"]).set_index("m")
    assert s.loc["a", "x_mean"] == 2.0
    assert s.loc["a", "x_n"] == 2 and s.loc["a", "x_n_failed"] == 1
    assert s.loc["b", "x_n_failed"] == 0


def test_paired_comparison() -> None:
    df = pd.DataFrame(
        {
            "scenario": "s",
            "budget": 10,
            "rep": [0, 1, 2, 0, 1, 2],
            "method": ["ref"] * 3 + ["new"] * 3,
            "rmse": [1.0, 2.0, 3.0, 0.9, 1.8, 2.9],
        }
    )
    out = paired_comparison(df, "rmse", "ref").set_index("method")
    assert out.loc["new", "diff_rmse"] == pytest.approx(-(0.1 + 0.2 + 0.1) / 3)
    assert out.loc["new", "p_better"] == 1.0
    assert out.loc["ref", "diff_rmse"] == 0.0


# --------------------------------------------------------------------- downstream
GRID = FieldGrid(20, 10)


def test_residual_ms_and_blocks() -> None:
    X = np.column_stack([np.ones(5), np.arange(5.0)])
    ms, df = residual_ms(X, 2 + 3 * np.arange(5.0))
    assert ms == pytest.approx(0.0, abs=1e-20) and df == 3
    b = rank_blocks(np.array([5.0, 1.0, 3.0, 2.0]), 2)
    assert list(b) == [1, 0, 1, 0]
    g = geometric_blocks(GRID, 4)
    assert np.all(np.bincount(g) == 4)
    # serpentine blocks are spatially compact: max within-block spread <= 3 columns or 1 row jump
    for k in range(50):
        m = np.flatnonzero(g == k)
        assert np.ptp(GRID.rows[m]) <= 1
    assert fisher_re_correction(10, 10) == 1.0
    assert fisher_re_correction(5, 20) < 1.0


def test_downstream_oracle_re_and_true_map() -> None:
    real = make_scenario("linear_gradient", GRID).simulate(np.random.default_rng(0))
    out = evaluate_downstream(real.Z, real.Z, GRID, np.random.default_rng(1))
    # using the truth as "map" reproduces the oracle exactly
    assert out["re_ancova"] == pytest.approx(out["re_ancova_oracle"])
    assert out["re_block"] == pytest.approx(out["re_block_oracle"])
    assert out["gain_ancova"] == pytest.approx(1.0)
    # a strongly heterogeneous field: oracle designs are much more efficient than CRD
    assert out["re_ancova_oracle"] > 2.0 and out["re_block_oracle"] > 2.0


def test_downstream_uninformative_map() -> None:
    real = make_scenario("hotspot", GRID).simulate(np.random.default_rng(2))
    noise = np.random.default_rng(3).normal(size=GRID.n)
    res = [
        evaluate_downstream(
            real.Z, noise, GRID, np.random.default_rng(s), TrialConfig(n_randomisations=10)
        )
        for s in range(5)
    ]
    # covariate unrelated to fertility -> RE ~ 1 (slightly below because a df is lost)
    re = np.mean([r["re_ancova"] for r in res])
    assert 0.9 < re < 1.1
    assert abs(np.mean([r["gain_ancova"] for r in res])) < 0.1


def test_downstream_errors() -> None:
    with pytest.raises(ValueError):
        evaluate_downstream(np.zeros(9), np.zeros(9), FieldGrid(3, 3), np.random.default_rng(0))
    out = evaluate_downstream(np.zeros(200), np.full(200, np.nan), GRID, np.random.default_rng(0))
    assert all(np.isnan(v) for v in out.values())
