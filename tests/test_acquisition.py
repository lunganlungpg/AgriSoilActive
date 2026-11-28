"""Milestone 4: acquisition functions and the active loop (spec V9-V11)."""

from __future__ import annotations

import numpy as np
import pytest

from agrisoilactive.acquisition import (
    ACQUISITIONS,
    HybridSpaceFilling,
    MutualInformation,
    condition_cov,
    get_acquisition,
    imse_reduction,
)
from agrisoilactive.active_loop import ActiveLearner
from agrisoilactive.field import FieldGrid, FloatArray, make_scenario
from agrisoilactive.surrogates import FitInfo, Kriging, Surrogate, make_surrogate

GRID = FieldGrid(12, 8)
PAR = {"range": 3.0, "sill": 2.0, "nugget": 0.1}


@pytest.fixture(scope="module")
def real():
    return make_scenario("homogeneous", GRID, sigma_lab=0.3).simulate(np.random.default_rng(0))


def _fixed_kriging(real, idx):
    return Kriging(nugget=0.1, params=PAR).fit(GRID.coords[idx], real.observe(idx))


def test_imse_reduction_nonnegative_and_monotone(real) -> None:
    rng = np.random.default_rng(1)
    idx = rng.choice(GRID.n, 8, replace=False)
    m = _fixed_kriging(real, idx)
    C = m.posterior_cov(GRID.coords)
    cand = np.setdiff1d(np.arange(GRID.n), idx)
    red = imse_reduction(C, cand, m.noise_variance)
    assert np.all(red >= -1e-12)
    totals = [np.trace(C)]
    for _ in range(10):
        c = int(cand[np.argmax(imse_reduction(C, cand, m.noise_variance))])
        C = condition_cov(C, c, m.noise_variance)
        cand = cand[cand != c]
        totals.append(np.trace(C))
    assert np.all(np.diff(totals) <= 1e-10)


def test_imse_monotone(real) -> None:
    """IMSE after refitting (fixed hyper-parameters) never increases as points are added."""
    order = np.random.default_rng(2).permutation(GRID.n)[:25]
    imse = [
        np.sum(_fixed_kriging(real, order[:k]).predict(GRID.coords, True)[1] ** 2)
        for k in range(5, 26)
    ]
    assert np.all(np.diff(imse) <= 1e-9)


def test_batch_conditioning_exact(real) -> None:
    """Rank-1 conditioning equals a refit with fixed hyper-parameters (incl. UK term)."""
    idx = np.random.default_rng(3).choice(GRID.n, 10, replace=False)
    for drift in ("constant", "linear"):
        m = Kriging(drift=drift, nugget=0.1, params=PAR).fit(GRID.coords[idx], real.observe(idx))
        C = m.posterior_cov(GRID.coords)
        new = [c for c in range(GRID.n) if c not in idx][:3]
        for c in new:
            C = condition_cov(C, c, m.noise_variance)
        idx2 = np.concatenate([idx, new])
        m2 = Kriging(drift=drift, nugget=0.1, params=PAR).fit(GRID.coords[idx2], real.observe(idx2))
        assert np.allclose(C, m2.posterior_cov(GRID.coords), atol=1e-8)


def test_mutual_information_bruteforce(real) -> None:
    idx = np.random.default_rng(4).choice(GRID.n, 6, replace=False)
    m = _fixed_kriging(real, idx)
    C = m.posterior_cov(GRID.coords)
    t2 = m.noise_variance
    alive = np.setdiff1d(np.arange(GRID.n), idx)
    d = MutualInformation._delta(C, alive, t2)
    for j in (0, 5, 40):
        c, rest = alive[j], np.delete(alive, j)
        Srr = C[np.ix_(rest, rest)] + t2 * np.eye(len(rest))
        cond = C[c, c] + t2 - C[c, rest] @ np.linalg.solve(Srr, C[rest, c])
        assert d[j] == pytest.approx((C[c, c] + t2) / cond, rel=1e-6)


def test_variance_batch_first_pick_is_argmax(real) -> None:
    idx = np.arange(0, GRID.n, 9)
    m = _fixed_kriging(real, idx)
    res = get_acquisition("variance").select(m, GRID, idx, 3, np.random.default_rng(0))
    _, sd = m.predict(GRID.coords, return_std=True)
    sd[idx] = -1
    assert res.indices[0] == int(np.argmax(sd))
    assert np.all(np.isnan(res.scores[idx]))


@pytest.mark.parametrize("acq", ACQUISITIONS)
@pytest.mark.parametrize("surr", ["ok", "pspline", "rf"])
@pytest.mark.parametrize("q", [1, 4])
def test_loop_budget_and_uniqueness(real, acq: str, surr: str, q: int) -> None:
    B = 23
    kw = {"n_estimators": 40} if surr == "rf" else {}
    s = make_surrogate(surr, domain=((0, 7), (0, 11)), random_state=0, **kw)
    res = ActiveLearner(s, acq, budget=B, pilot_size=8, batch_size=q, checkpoints=(10, 15)).run(
        real, np.random.default_rng(5)
    )
    assert len(res.order) == B
    assert len(np.unique(res.order)) == B
    assert set(res.checkpoints) == {10, 15, B}
    for n, cp in res.checkpoints.items():
        assert len(cp.sampled) == n
        assert np.array_equal(cp.sampled, res.order[:n])
        assert np.all(np.isfinite(cp.mean))
    assert all(len(s.selected) <= q for s in res.steps)
    assert sum(len(s.selected) for s in res.steps) == B - 8


def test_loop_reproducible(real) -> None:
    a = ActiveLearner("ok", "imse", 18, 8, random_state=1).run(real, np.random.default_rng(9))
    b = ActiveLearner("ok", "imse", 18, 8, random_state=1).run(real, np.random.default_rng(9))
    assert np.array_equal(a.order, b.order)


class _Flaky(Surrogate):
    """Fails on every second fit to exercise failure handling."""

    exact_covariance = True

    def __init__(self) -> None:
        super().__init__()
        self.calls = 0
        self.inner = Kriging(nugget=0.1, params=PAR)

    def fit(self, S: FloatArray, y: FloatArray) -> _Flaky:
        self.calls += 1
        if self.calls % 2 == 0:
            raise np.linalg.LinAlgError("synthetic failure")
        self.inner.fit(S, y)
        self.fit_info = FitInfo()
        self._fitted = True
        return self

    def _predict(self, S: FloatArray) -> tuple[FloatArray, FloatArray]:
        return self.inner.predict(S, return_std=True)

    def posterior_cov(self, Sa: FloatArray, Sb: FloatArray | None = None) -> FloatArray:
        return self.inner.posterior_cov(Sa, Sb)

    @property
    def noise_variance(self) -> float:
        return self.inner.noise_variance


def test_fit_failures_are_recorded_not_discarded(real) -> None:
    res = ActiveLearner(_Flaky(), "imse", budget=16, pilot_size=8).run(
        real, np.random.default_rng(0)
    )
    assert len(res.order) == 16 and len(set(res.order.tolist())) == 16
    assert res.n_fit_failures == 4
    assert res.n_fallbacks == 4
    assert all("synthetic failure" in s.message for s in res.steps if s.fit_failed)


def test_failed_checkpoint_is_flagged(real) -> None:
    res = ActiveLearner(_Flaky(), "variance", budget=9, pilot_size=8).run(
        real, np.random.default_rng(0)
    )
    cp = res.checkpoints[9]
    assert cp.failed and np.all(np.isnan(cp.mean))


def test_history_and_validation(real) -> None:
    res = ActiveLearner("ok", "hybrid", 12, 8, record_history=True).run(
        real, np.random.default_rng(0)
    )
    assert len(res.history) == 4 and res.history[0]["scores"].shape == (GRID.n,)
    with pytest.raises(ValueError):
        ActiveLearner("ok", "imse", 5, 8)
    with pytest.raises(ValueError):
        ActiveLearner("ok", "imse", 10, 5, checkpoints=(3,))
    with pytest.raises(ValueError):
        ActiveLearner("ok", "imse", 10, 5, batch_size=0)
    with pytest.raises(ValueError):
        get_acquisition("ucb")
    with pytest.raises(ValueError):
        HybridSpaceFilling(1.5)
    m = _fixed_kriging(real, np.arange(10))
    with pytest.raises(ValueError):
        get_acquisition("imse").select(m, GRID, np.arange(10), 0, np.random.default_rng(0))


def test_hybrid_spreads_points(real) -> None:
    """With w = 1 the hybrid rule is pure farthest-point sampling."""
    idx = np.array([0, 1, 2])
    m = _fixed_kriging(real, np.arange(10))
    res = HybridSpaceFilling(1.0).select(m, GRID, idx, 1, np.random.default_rng(0))
    d = np.linalg.norm(GRID.coords - GRID.coords[idx][:, None], axis=2).min(0)
    assert d[res.indices[0]] == pytest.approx(d.max())
