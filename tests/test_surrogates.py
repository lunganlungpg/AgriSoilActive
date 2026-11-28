"""Milestone 3: surrogate correctness (spec V6-V8)."""

from __future__ import annotations

import numpy as np
import pytest

from agrisoilactive.field import FieldGrid, correlation, make_scenario, pairwise_distance
from agrisoilactive.surrogates import (
    SURROGATES,
    GradientBoostingSurrogate,
    Kriging,
    PSpline2D,
    RandomForestSurrogate,
    SpatialFeatures,
    make_surrogate,
)

GRID = FieldGrid(20, 10)
DOMAIN = ((0.0, 9.0), (0.0, 19.0))


def _data(n: int = 30, seed: int = 0, sigma_lab: float = 0.3):
    scen = make_scenario("homogeneous", GRID, sigma_lab=sigma_lab)
    real = scen.simulate(np.random.default_rng(seed))
    idx = np.random.default_rng(seed + 100).choice(GRID.n, n, replace=False)
    return real, idx, GRID.coords[idx], real.observe(idx)


@pytest.mark.parametrize("kernel,nu", [("exponential", 0.5), ("matern", 1.5), ("matern", 2.5)])
@pytest.mark.parametrize("drift", ["constant", "linear"])
def test_kriging_exact_interpolation(kernel: str, nu: float, drift: str) -> None:
    real, idx, S, _ = _data(25, sigma_lab=0.0)
    y = real.Z[idx]
    m = Kriging(kernel=kernel, nu=nu, drift=drift, nugget=0.0, random_state=1).fit(S, y)
    mean, sd = m.predict(S, return_std=True)
    assert np.allclose(mean, y, atol=1e-6 * np.abs(y).max())
    assert np.all(sd < 1e-4 * y.std())
    assert m.noise_variance < 1e-12


def _ok_by_hand(S, y, Ss, ell, s2, tau2, nu=1.5):
    """Textbook ordinary-kriging equations (independent implementation)."""
    K = s2 * correlation(pairwise_distance(S) / ell, "matern", nu) + tau2 * np.eye(len(S))
    k = s2 * correlation(pairwise_distance(Ss, S) / ell, "matern", nu)
    one = np.ones(len(S))
    Ki = np.linalg.inv(K)
    mu = (one @ Ki @ y) / (one @ Ki @ one)
    mean = mu + k @ Ki @ (y - mu)
    u = 1.0 - k @ Ki @ one
    var = s2 - np.sum((k @ Ki) * k, 1) + u**2 / (one @ Ki @ one)
    return mean, var


def test_kriging_analytic_1d() -> None:
    x = np.array([0.0, 1.0, 2.5, 4.0, 6.0])
    S = np.column_stack([x, np.zeros_like(x)])
    y = np.array([1.0, 2.0, 0.5, -1.0, 0.3])
    Ss = np.column_stack([np.linspace(-1, 7, 17), np.zeros(17)])
    par = {"range": 1.7, "sill": 2.0, "nugget": 0.1}
    m = Kriging(nugget=0.1, params=par).fit(S, y)
    mean, sd = m.predict(Ss, return_std=True)
    em, ev = _ok_by_hand(S, y, Ss, 1.7, 2.0, 0.1)
    assert np.allclose(mean, em, atol=1e-8)
    assert np.allclose(sd**2, ev, atol=1e-8)


def test_kriging_analytic_2d_two_points() -> None:
    # Simple closed form check: known mean via huge sample of symmetric points
    S = np.array([[0.0, 0.0], [3.0, 4.0]])
    y = np.array([1.0, 3.0])
    Ss = np.array([[1.5, 2.0], [0.0, 0.0], [200.0, 200.0]])
    m = Kriging(kernel="exponential", nugget=0.0, params={"range": 5.0, "sill": 1.0}).fit(S, y)
    mean, sd = m.predict(Ss, return_std=True)
    # midpoint of a symmetric pair -> average; observed point -> exact; far away -> GLS mean
    assert mean[0] == pytest.approx(2.0, abs=1e-9)
    assert mean[1] == pytest.approx(1.0, abs=1e-6)
    assert mean[2] == pytest.approx(2.0, abs=1e-3)
    # analytic variance at the midpoint: r = exp(-0.5), rho12 = exp(-1)
    r, c = np.exp(-0.5), np.exp(-1.0)
    k = np.array([r, r])
    K = np.array([[1, c], [c, 1]])
    Ki = np.linalg.inv(K)
    one = np.ones(2)
    v = 1 - k @ Ki @ k + (1 - k @ Ki @ one) ** 2 / (one @ Ki @ one)
    assert sd[0] ** 2 == pytest.approx(v, rel=1e-6)


def test_posterior_cov_matches_predict_var() -> None:
    _, _, S, y = _data(30)
    for name in ("ok", "uk", "pspline"):
        m = make_surrogate(name, domain=DOMAIN, random_state=0).fit(S, y)
        _, sd = m.predict(GRID.coords, return_std=True)
        C = m.posterior_cov(GRID.coords)
        assert np.allclose(np.diag(C), sd**2, rtol=1e-6, atol=1e-10)
        assert np.allclose(C, C.T, atol=1e-8)
        C2 = m.posterior_cov(GRID.coords[:5], GRID.coords[5:9])
        assert np.allclose(C2, C[:5, 5:9], atol=1e-8)


def test_reml_recovers_parameters_roughly() -> None:
    _, _, S, y = _data(150, seed=4, sigma_lab=0.3)
    m = Kriging(random_state=0).fit(S, y)
    p = m.params
    assert m.fit_info.converged
    assert 1.5 < p["range"] < 10.0  # true 4
    assert 0.6 < p["sill"] < 6.0  # true 2
    assert p["nugget"] < 0.5  # true 0.09


def test_ml_and_fixed_nugget_modes() -> None:
    _, _, S, y = _data(30)
    a = Kriging(method="ml", random_state=0).fit(S, y)
    b = Kriging(nugget=0.09, random_state=0).fit(S, y)
    assert b.params["nugget"] == pytest.approx(0.09)
    for m in (a, b):
        mean, sd = m.predict(GRID.coords, return_std=True)
        assert np.all(np.isfinite(mean)) and np.all(sd >= 0)
    with pytest.raises(ValueError):
        Kriging(method="bayes")


def test_kriging_records_degenerate_fit() -> None:
    S = np.random.default_rng(0).uniform(0, 9, (10, 2))
    m = Kriging(random_state=0).fit(S, np.full(10, 3.0))
    assert not m.fit_info.converged and m.fit_info.fallback
    assert np.allclose(m.predict(S), 3.0)


def test_kriging_too_few_points() -> None:
    with pytest.raises(ValueError):
        Kriging(drift="quadratic").fit(np.zeros((4, 2)) + np.arange(4)[:, None], np.arange(4.0))


@pytest.mark.parametrize("name", SURROGATES)
def test_all_surrogates_finite(name: str) -> None:
    real, _, S, y = _data(25, seed=2)
    m = make_surrogate(name, domain=DOMAIN, random_state=3).fit(S, y)
    mean, sd = m.predict(GRID.coords, return_std=True)
    assert mean.shape == sd.shape == (GRID.n,)
    assert np.all(np.isfinite(mean)) and np.all(np.isfinite(sd)) and np.all(sd >= 0)
    assert sd.mean() > 0
    assert m.fit_info.runtime > 0
    assert np.isfinite(m.noise_variance)
    # better than predicting the sample mean
    rmse = np.sqrt(np.mean((mean - real.Z) ** 2))
    assert rmse < np.sqrt(np.mean((y.mean() - real.Z) ** 2)) * 1.05


@pytest.mark.parametrize("name", ["ok", "pspline", "rf", "gbm"])
def test_committee_and_reproducibility(name: str) -> None:
    _, _, S, y = _data(25, seed=5)
    m1 = make_surrogate(name, domain=DOMAIN, random_state=7).fit(S, y)
    m2 = make_surrogate(name, domain=DOMAIN, random_state=7).fit(S, y)
    assert np.array_equal(m1.predict(GRID.coords), m2.predict(GRID.coords))
    P = m1.committee_predictions(GRID.coords[:20], n_members=12, rng=np.random.default_rng(0))
    assert P.ndim == 2 and P.shape[1] == 20 and P.shape[0] >= 10


def test_tree_posterior_cov_is_ensemble_cov() -> None:
    _, _, S, y = _data(25, seed=5)
    m = RandomForestSurrogate(n_estimators=50, random_state=0, domain=DOMAIN).fit(S, y)
    P = m.committee_predictions(GRID.coords[:6])
    assert np.allclose(m.posterior_cov(GRID.coords[:6]), np.cov(P.T))
    _, sd = m.predict(GRID.coords[:6], return_std=True)
    assert np.allclose(sd**2, np.diag(np.cov(P.T)))
    m2 = RandomForestSurrogate(
        n_estimators=50, random_state=0, domain=DOMAIN, uncertainty="trees+oob"
    ).fit(S, y)
    assert np.all(m2.predict(GRID.coords[:6], return_std=True)[1] > sd)


def test_gbm_quantile_and_errors() -> None:
    _, _, S, y = _data(25, seed=5)
    q = GradientBoostingSurrogate(mode="quantile", random_state=0).fit(S, y)
    assert q.name == "GBM-Q"
    with pytest.raises(NotImplementedError):
        q.committee_predictions(S)
    with pytest.raises(ValueError):
        GradientBoostingSurrogate(mode="bayes")
    with pytest.raises(ValueError):
        make_surrogate("svm")
    with pytest.raises(RuntimeError):
        Kriging().predict(S)
    with pytest.raises(ValueError):
        Kriging().fit(S, y[:-1])


def test_spatial_features_loo() -> None:
    S = np.array([[0.0, 0.0], [1.0, 0.0], [5.0, 5.0]])
    y = np.array([1.0, 3.0, 10.0])
    f = SpatialFeatures(((0, 5), (0, 5)), k=1).fit(S, y)
    X = f.transform(S)
    # IDW feature of point 0 must use point 1 (its nearest *other* observation), never itself
    assert X[0, -2] == pytest.approx(3.0)
    assert X[1, -2] == pytest.approx(1.0)
    assert X[0, -1] == pytest.approx(1.0)


def test_pspline_fixed_lambda_and_smoothing() -> None:
    _, _, S, y = _data(40, seed=1)
    rough = PSpline2D(domain=DOMAIN, lambdas=(1e-4, 1e-4)).fit(S, y)
    smooth = PSpline2D(domain=DOMAIN, lambdas=(1e4, 1e4)).fit(S, y)
    assert rough.fit_info.params["edf"] > smooth.fit_info.params["edf"]
    # infinite smoothing -> planar fit (null space of 2nd-order penalty, edf ~ 4)
    assert smooth.fit_info.params["edf"] == pytest.approx(4.0, abs=0.3)
    with pytest.raises(ValueError):
        PSpline2D().fit(S[:3], y[:3])


# ------------------------------------------------------------------ anisotropy
def test_aniso_kriging_equals_isotropic_on_transformed_coords() -> None:
    from agrisoilactive.field import anisotropic_transform

    _, _, S, y = _data(30, seed=3)
    par = {"range": 6.0, "sill": 1.5, "nugget": 0.1, "angle": 30.0, "ratio": 0.4}
    a = Kriging(anisotropy=True, nugget=0.1, params=par).fit(S, y)
    T, Tg = anisotropic_transform(S, 30.0, 0.4), anisotropic_transform(GRID.coords, 30.0, 0.4)
    b = Kriging(nugget=0.1, params=par).fit(T, y)
    ma, sa = a.predict(GRID.coords, return_std=True)
    mb, sb = b.predict(Tg, return_std=True)
    # the constant-mean drift is invariant to the linear transform -> identical predictor
    assert np.allclose(ma, mb, atol=1e-8) and np.allclose(sa, sb, atol=1e-8)
    assert np.allclose(a.posterior_cov(GRID.coords[:9]), b.posterior_cov(Tg[:9]), atol=1e-8)


def test_aniso_ratio_one_is_isotropic() -> None:
    _, _, S, y = _data(25, seed=1)
    par = {"range": 4.0, "sill": 2.0, "nugget": 0.1, "angle": 70.0, "ratio": 1.0}
    a = Kriging(anisotropy=True, nugget=0.1, params=par).fit(S, y)
    b = Kriging(nugget=0.1, params=par).fit(S, y)
    assert np.allclose(a.predict(GRID.coords), b.predict(GRID.coords), atol=1e-10)


def test_aniso_kriging_recovers_direction_and_ratio() -> None:
    scen = make_scenario("anisotropic_matern", GRID)  # truth: 30 degrees, ratio 0.3
    angles, ratios = [], []
    for r in range(4):
        real = scen.simulate(np.random.default_rng(r))
        idx = np.random.default_rng(100 + r).choice(GRID.n, 150, replace=False)
        m = make_surrogate("ok_aniso", random_state=r).fit(GRID.coords[idx], real.observe(idx))
        angles.append(m.params["anisotropy_angle"])
        ratios.append(m.params["anisotropy_ratio"])
        assert m.name == "OK-aniso" and m.fit_info.n_starts >= 3
    assert 15.0 < np.mean(angles) < 45.0
    assert 0.15 < np.mean(ratios) < 0.5
