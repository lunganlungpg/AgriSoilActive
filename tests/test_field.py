"""Milestone 2: field geometry, covariance validity and static designs (spec V1-V5)."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from agrisoilactive.baselines import DESIGNS, get_design, maximin, min_distance, simple_random
from agrisoilactive.field import (
    SCENARIOS,
    CovarianceError,
    CovarianceModel,
    FieldGrid,
    HotspotTrend,
    LinearTrend,
    QuadraticTrend,
    StripingTrend,
    _matern_bessel,
    correlation,
    make_scenario,
    validate_covariance,
)

GRID = FieldGrid(20, 10)


def test_grid_geometry() -> None:
    g = FieldGrid(3, 4, dx=2.0, dy=1.5)
    assert g.n == 12
    S = g.coords
    assert S.shape == (12, 2)
    assert np.allclose(S[g.index(2, 3)], [6.0, 3.0])
    assert np.array_equal(g.to_matrix(np.arange(12))[1], [4, 5, 6, 7])
    with pytest.raises(ValueError):
        FieldGrid(0, 3)


@pytest.mark.parametrize(
    ("kernel", "nu", "aniso", "vslope", "rslope"),
    list(
        itertools.product(
            ["exponential", "matern", "gaussian"],
            [0.5, 1.5, 2.5],
            [1.0, 0.4],
            [0.0, 1.0],
            [0.0, 1.0],
        )
    ),
)
def test_covariance_pd_all_models(
    kernel: str, nu: float, aniso: float, vslope: float, rslope: float
) -> None:
    cov = CovarianceModel(
        kernel,
        sill=1.3,
        range_=3.0,
        nu=nu,
        nugget=1e-6 if kernel != "exponential" else 0.0,
        anisotropy_angle=35.0,
        anisotropy_ratio=aniso,
        variance_slope=vslope,
        range_slope=rslope,
    )
    K = cov.matrix(GRID.coords, grid=GRID)
    assert np.array_equal(K, K.T)
    L = validate_covariance(K)
    assert np.allclose(L @ L.T, K, atol=1e-9)


def test_gaussian_nugget_guard() -> None:
    cov = CovarianceModel("gaussian", sill=2.0, range_=6.0)
    assert cov.nugget_guard == pytest.approx(2e-8)
    K = cov.matrix(GRID.coords)
    assert np.allclose(np.diag(K), 2.0 + 2e-8)


def test_gaussian_without_guard_is_rejected() -> None:
    cov = CovarianceModel("gaussian", sill=1.0, range_=8.0)
    K = cov.matrix(GRID.coords, add_nugget=False)
    with pytest.raises(CovarianceError):
        validate_covariance(K)


@pytest.mark.parametrize("nu", [0.5, 1.5, 2.5])
def test_matern_closed_form_matches_bessel(nu: float) -> None:
    h = np.linspace(0, 5, 101)
    assert np.allclose(correlation(h, "matern", nu), _matern_bessel(h, nu), atol=1e-12)
    assert correlation(np.array([0.0]), "matern", nu)[0] == 1.0


def test_general_nu_and_bad_kernel() -> None:
    r = correlation(np.array([0.0, 1.0, 50.0]), "matern", 1.0)
    assert r[0] == 1.0 and 0 < r[1] < 1 and r[2] < 1e-10
    with pytest.raises(ValueError):
        correlation(np.array([1.0]), "spherical")


def test_validate_rejects_non_pd() -> None:
    with pytest.raises(CovarianceError, match="symmetric"):
        validate_covariance(np.array([[1.0, 0.5], [0.4, 1.0]]))
    with pytest.raises(CovarianceError):
        validate_covariance(np.array([[1.0, 2.0], [2.0, 1.0]]))
    with pytest.raises(CovarianceError, match="non-finite"):
        validate_covariance(np.array([[np.nan, 0.0], [0.0, 1.0]]))
    with pytest.raises(CovarianceError):
        validate_covariance(np.ones((3, 3)))  # rank 1


def test_anisotropy_direction() -> None:
    cov = CovarianceModel("exponential", 1.0, 4.0, anisotropy_angle=0.0, anisotropy_ratio=0.25)
    S = np.array([[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]])
    K = cov.matrix(S)
    assert K[0, 1] > K[0, 2]  # correlation persists along the major (x) axis
    assert K[0, 1] == pytest.approx(np.exp(-0.5))
    assert K[0, 2] == pytest.approx(np.exp(-2.0))


def test_nonstationary_variance_regime() -> None:
    cov = CovarianceModel("matern", 1.0, 3.0, 1.5, variance_slope=1.0)
    d = np.diag(cov.matrix(GRID.coords, grid=GRID))
    x = GRID.coords[:, 0]
    assert d[x == x.max()].mean() > d[x == 0].mean()


def test_paciorek_reduces_to_stationary() -> None:
    a = CovarianceModel("matern", 1.0, 3.0, 2.5, range_slope=1e-12).matrix(GRID.coords, grid=GRID)
    b = CovarianceModel("matern", 1.0, 3.0, 2.5).matrix(GRID.coords, grid=GRID)
    assert np.allclose(a, b, atol=1e-9)


def test_trends() -> None:
    g = GRID
    lin = LinearTrend(4.0, 0.0)(g)
    assert lin.max() - lin.min() == pytest.approx(4.0)
    assert abs(QuadraticTrend(5.0)(g).mean()) < 1e-12
    st = StripingTrend(1.0, 0.0, 4.0)(g)
    assert np.allclose(g.to_matrix(st)[:, 0], g.to_matrix(st)[:, 5])
    hs = HotspotTrend(((0.5, 0.5),), (3.0,), (1.0,))(g)
    assert hs.max() <= 3.0 + 1e-12 and hs.max() > 2.0
    with pytest.raises(ValueError):
        HotspotTrend(((0.5, 0.5),), (1.0, 2.0), (1.0,))


@pytest.mark.parametrize("name", SCENARIOS)
def test_scenarios_simulate(name: str) -> None:
    scen = make_scenario(name, GRID)
    r1 = scen.simulate(np.random.default_rng(3))
    r2 = scen.simulate(np.random.default_rng(3))
    assert np.array_equal(r1.Z, r2.Z)
    assert np.allclose(r1.Z, r1.mu + r1.trend + r1.eta)
    assert np.allclose(r1.y - r1.Z, r1.eps)
    assert np.all(np.isfinite(r1.Z))
    idx = np.array([0, 5, 7])
    assert np.array_equal(r1.observe(idx), r1.y[idx])


def test_simulation_moments() -> None:
    g = FieldGrid(4, 4)
    scen = make_scenario("homogeneous", g)
    K = scen.covariance_matrix()
    rng = np.random.default_rng(11)
    etas = np.array([scen.simulate(rng).eta for _ in range(6000)])
    emp = np.cov(etas.T)
    # Monte Carlo tolerance: sd of a sample covariance ~ sqrt((K_ii K_jj + K_ij^2)/M)
    tol = 5 * np.sqrt((np.outer(np.diag(K), np.diag(K)) + K**2) / 6000)
    assert np.all(np.abs(emp - K) < tol)


def test_unknown_scenario() -> None:
    with pytest.raises(ValueError):
        make_scenario("volcano", GRID)


# --------------------------------------------------------------------- designs
@pytest.mark.parametrize("name", sorted(DESIGNS))
@pytest.mark.parametrize("n", [1, 7, 20, 35, 50, 199])
def test_designs_size_and_uniqueness(name: str, n: int) -> None:
    idx = get_design(name)(GRID, n, np.random.default_rng(n))
    assert len(idx) == n
    assert len(np.unique(idx)) == n
    assert idx.min() >= 0 and idx.max() < GRID.n
    assert idx.dtype == np.int64


@pytest.mark.parametrize("name", sorted(DESIGNS))
def test_designs_respect_exclude(name: str) -> None:
    excl = simple_random(GRID, 30, np.random.default_rng(0))
    idx = get_design(name)(GRID, 25, np.random.default_rng(1), exclude=excl)
    assert len(idx) == 25 and len(np.unique(idx)) == 25
    assert not set(idx.tolist()) & set(excl.tolist())


@pytest.mark.parametrize("name", sorted(DESIGNS))
def test_designs_reproducible(name: str) -> None:
    d = get_design(name)
    assert np.array_equal(
        d(GRID, 20, np.random.default_rng(5)), d(GRID, 20, np.random.default_rng(5))
    )


def test_designs_reject_oversize() -> None:
    with pytest.raises(ValueError):
        simple_random(GRID, 201, np.random.default_rng(0))
    with pytest.raises(ValueError):
        get_design("nope")


def test_zero_size_designs() -> None:
    for d in DESIGNS.values():
        assert len(d(GRID, 0, np.random.default_rng(0))) == 0


def test_maximin_beats_random() -> None:
    rng = np.random.default_rng(2)
    mm = np.mean([min_distance(GRID, maximin(GRID, 20, rng)) for _ in range(5)])
    sr = np.mean([min_distance(GRID, simple_random(GRID, 20, rng)) for _ in range(20)])
    assert mm > sr
    assert min_distance(GRID, np.array([3])) == np.inf


def test_stratified_covers_strata() -> None:
    idx = get_design("stratified")(GRID, 20, np.random.default_rng(0))
    rows = GRID.rows[idx]
    # every quarter of the field (5 rows) receives samples
    assert all(np.any((rows >= 5 * k) & (rows < 5 * (k + 1))) for k in range(4))


def test_maximin_pairs_contains_close_pairs() -> None:
    from agrisoilactive.baselines import maximin_pairs

    idx = maximin_pairs(GRID, 30, np.random.default_rng(0), pair_fraction=0.2)
    D = np.linalg.norm(GRID.coords[idx][:, None] - GRID.coords[idx][None], axis=2)
    np.fill_diagonal(D, np.inf)
    assert np.sum(D.min(1) <= 1.0 + 1e-9) >= 2 * 6  # 6 pairs -> at least 12 close points
    # pair_fraction = 0 reduces exactly to the maximin design
    a = maximin_pairs(GRID, 25, np.random.default_rng(4), pair_fraction=0.0)
    assert np.array_equal(a, maximin(GRID, 25, np.random.default_rng(4)))
    with pytest.raises(ValueError):
        maximin_pairs(GRID, 10, np.random.default_rng(0), pair_fraction=1.0)
