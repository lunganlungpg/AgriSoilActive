"""Surrogate models with a unified interface (spec §4).

All surrogates implement

* ``fit(S, y) -> self``
* ``predict(S, return_std=False)`` -> mean, or ``(mean, std)`` of the latent ``Z``
* ``posterior_cov(Sa, Sb=None)``   -> posterior covariance of ``Z`` (exact for
  Kriging and P-splines, ensemble-empirical for tree models)
* ``noise_variance``               -> estimated measurement-noise variance
* ``committee_predictions(S, ...)`` -> ``(E, m)`` matrix used by query-by-committee
* ``fit_info``                      -> :class:`FitInfo`, always populated, never hidden

>>> import numpy as np
>>> from agrisoilactive.surrogates import make_surrogate
>>> S = np.random.default_rng(0).uniform(0, 10, (15, 2)); y = np.sin(S[:, 0])
>>> m = make_surrogate("ok", random_state=0).fit(S, y)
>>> mean, sd = m.predict(S, return_std=True)
"""

from __future__ import annotations

import time
import warnings
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any, Literal, overload

import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_solve, cholesky, solve_triangular
from scipy.optimize import minimize
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor

from .field import FloatArray, anisotropic_transform, correlation, pairwise_distance

__all__ = [
    "SURROGATES",
    "FitInfo",
    "GradientBoostingSurrogate",
    "Kriging",
    "PSpline2D",
    "RandomForestSurrogate",
    "SpatialFeatures",
    "Surrogate",
    "make_surrogate",
]

Domain = tuple[tuple[float, float], tuple[float, float]]
JITTER = 1e-10


@dataclass
class FitInfo:
    """Diagnostics of one ``fit`` call. Failures are recorded, never discarded."""

    converged: bool = True
    fallback: bool = False
    message: str = ""
    n_starts: int = 0
    n_failed_starts: int = 0
    at_bound: bool = False
    objective: float = float("nan")
    params: dict[str, float] = field(default_factory=dict)
    runtime: float = 0.0


class Surrogate(ABC):
    """Abstract base class for all surrogates."""

    name: str = "surrogate"
    exact_covariance: bool = False  # True if posterior_cov is model-exact

    def __init__(self) -> None:
        self.fit_info = FitInfo()
        self._fitted = False

    @abstractmethod
    def fit(self, S: FloatArray, y: FloatArray) -> Surrogate: ...

    @abstractmethod
    def _predict(self, S: FloatArray) -> tuple[FloatArray, FloatArray]: ...

    @overload
    def predict(self, S: FloatArray, return_std: Literal[False] = ...) -> FloatArray: ...
    @overload
    def predict(
        self, S: FloatArray, return_std: Literal[True]
    ) -> tuple[FloatArray, FloatArray]: ...

    def predict(
        self, S: FloatArray, return_std: bool = False
    ) -> FloatArray | tuple[FloatArray, FloatArray]:
        """Predict latent ``Z`` at ``S``; optionally its predictive standard deviation."""
        if not self._fitted:
            raise RuntimeError(f"{self.name}: call fit() before predict()")
        mean, sd = self._predict(np.asarray(S, dtype=float))
        return (mean, sd) if return_std else mean

    @abstractmethod
    def posterior_cov(self, Sa: FloatArray, Sb: FloatArray | None = None) -> FloatArray: ...

    @property
    @abstractmethod
    def noise_variance(self) -> float: ...

    def committee_predictions(
        self, S: FloatArray, n_members: int = 30, rng: np.random.Generator | None = None
    ) -> FloatArray:
        """Committee predictions ``(E, m)``; default = posterior draws (Gaussian surrogates)."""
        rng = np.random.default_rng(0) if rng is None else rng
        mean = self.predict(S)
        C = self.posterior_cov(S)
        w, V = np.linalg.eigh(0.5 * (C + C.T))
        root = V * np.sqrt(np.clip(w, 0, None))
        return np.asarray(mean[None, :] + rng.standard_normal((n_members, len(mean))) @ root.T)

    @staticmethod
    def _check_xy(S: FloatArray, y: FloatArray) -> tuple[FloatArray, FloatArray]:
        S = np.asarray(S, dtype=float)
        y = np.asarray(y, dtype=float).ravel()
        if S.ndim != 2 or S.shape[1] != 2 or len(S) != len(y):
            raise ValueError("S must be (n, 2) and y length n")
        if not (np.all(np.isfinite(S)) and np.all(np.isfinite(y))):
            raise ValueError("non-finite training data")
        return S, y


# ---------------------------------------------------------------------------
# Kriging
# ---------------------------------------------------------------------------
def _drift_basis(S: FloatArray, drift: str, centre: FloatArray, scale: float) -> FloatArray:
    U = (S - centre) / scale
    one = np.ones((len(S), 1))
    if drift == "constant":
        return one
    if drift == "linear":
        return np.column_stack([one, U])
    if drift == "quadratic":
        return np.column_stack([one, U, U[:, 0] ** 2, U[:, 0] * U[:, 1], U[:, 1] ** 2])
    raise ValueError(f"unknown drift {drift!r}")


class Kriging(Surrogate):
    """Ordinary (``drift="constant"``) or Universal Kriging with REML/ML estimation.

    Parameters
    ----------
    kernel, nu:
        Covariance family (see :func:`agrisoilactive.field.correlation`).
    drift:
        ``"constant"`` (OK), ``"linear"`` or ``"quadratic"`` (UK).
    method:
        ``"reml"`` (default) or ``"ml"``.
    nugget:
        ``"fit"`` to estimate the nugget, or a fixed non-negative value
        (``0.0`` gives an exact interpolator).
    params:
        Fixed hyper-parameters ``{"range", "sill", "nugget"}`` (plus ``"angle"`` in
        degrees and ``"ratio"`` when ``anisotropy=True``); skips estimation.
    n_restarts:
        Random multi-starts in addition to the default and warm starts.
    anisotropy:
        Estimate geometric anisotropy: the major-axis angle (degrees, [0, 180)) and the
        minor/major range ratio (0.1-1) are added to the REML parameters, using the
        same coordinate transform as the simulator (spec §3.2). ``range`` is then the
        major-axis range.
    """

    exact_covariance = True

    def __init__(
        self,
        kernel: str = "matern",
        nu: float = 1.5,
        drift: str = "constant",
        method: str = "reml",
        nugget: str | float = "fit",
        params: dict[str, float] | None = None,
        n_restarts: int = 2,
        random_state: int | None = None,
        warm_start: bool = True,
        anisotropy: bool = False,
    ) -> None:
        super().__init__()
        if method not in ("reml", "ml"):
            raise ValueError("method must be 'reml' or 'ml'")
        self.kernel, self.nu, self.drift, self.method = kernel, nu, drift, method
        self.nugget = nugget
        self.fixed_params = params
        self.n_restarts = n_restarts
        self.warm_start = warm_start
        self._rng = np.random.default_rng(random_state)
        self._last_theta: FloatArray | None = None
        self.anisotropy = anisotropy
        self._aniso: tuple[float, float] = (0.0, 1.0)  # (angle in degrees, ratio)
        self._n_core = 1
        base = {"constant": "OK", "linear": "UK", "quadratic": "UK2"}.get(drift, "kriging")
        self.name = base + ("-aniso" if anisotropy else "")

    # -- likelihood ---------------------------------------------------------
    def _corr(
        self,
        A: FloatArray,
        B: FloatArray | None,
        ell: float,
        aniso: tuple[float, float] | None = None,
    ) -> FloatArray:
        angle, ratio = self._aniso if aniso is None else aniso
        if ratio < 1.0:
            A = anisotropic_transform(A, angle, ratio)
            B = None if B is None else anisotropic_transform(B, angle, ratio)
        return correlation(pairwise_distance(A, B) / ell, self.kernel, self.nu)

    def _theta_aniso(self, theta: FloatArray) -> tuple[float, float]:
        """(angle in degrees, ratio) encoded in ``theta`` (isotropic if not estimated)."""
        if not self.anisotropy:
            return (0.0, 1.0)
        c = self._n_core
        return (float(np.rad2deg(theta[c])), float(np.exp(theta[c + 1])))

    def _min_g(self) -> float:
        return 1e-6 if self.kernel == "gaussian" else JITTER

    def _neg_loglik(self, theta: FloatArray) -> float:
        """Negative (restricted) log-likelihood; ``theta`` meaning depends on nugget mode."""
        n, p = self._n, self._F.shape[1]
        try:
            ell = float(np.exp(theta[0]))
            R = self._corr(self._S, None, ell, self._theta_aniso(theta))
            if self._mode == "profile":
                g = float(np.exp(theta[1])) if self._n_core > 1 else self._g_fixed
                V = R + (g + self._min_g()) * np.eye(n)
                Lc = cholesky(V, lower=True)
                Vy = cho_solve((Lc, True), self._y)
                VF = cho_solve((Lc, True), self._F)
                A = self._F.T @ VF
                beta = np.linalg.solve(A, self._F.T @ Vy)
                r = self._y - self._F @ beta
                q = float(r @ cho_solve((Lc, True), r))
                logdetV = 2.0 * float(np.sum(np.log(np.diag(Lc))))
                if self.method == "reml":
                    val = (n - p) * np.log(q / (n - p)) + logdetV + np.linalg.slogdet(A)[1]
                else:
                    val = n * np.log(q / n) + logdetV
            else:  # fixed nugget tau2 > 0: theta = (log ell, log sigma2)
                s2 = float(np.exp(theta[1]))
                K = s2 * R + (self._tau2_fixed + JITTER) * np.eye(n)
                Lc = cholesky(K, lower=True)
                KF = cho_solve((Lc, True), self._F)
                A = self._F.T @ KF
                beta = np.linalg.solve(A, self._F.T @ cho_solve((Lc, True), self._y))
                r = self._y - self._F @ beta
                q = float(r @ cho_solve((Lc, True), r))
                val = 2.0 * float(np.sum(np.log(np.diag(Lc)))) + q
                if self.method == "reml":
                    val += np.linalg.slogdet(A)[1]
            return float(0.5 * val) if np.isfinite(val) else 1e25
        except (np.linalg.LinAlgError, ValueError, FloatingPointError):
            return 1e25

    # -- fit ------------------------------------------------------------------
    def fit(self, S: FloatArray, y: FloatArray) -> Kriging:
        t0 = time.perf_counter()
        S, y = self._check_xy(S, y)
        self._ymean, self._ysd = float(y.mean()), float(y.std()) or 1.0
        self._S, self._y, self._n = S, (y - self._ymean) / self._ysd, len(y)
        self._centre = S.mean(0)
        D = pairwise_distance(S)
        dmax = float(D.max()) if len(S) > 1 else 1.0
        dpos = D[D > 0]
        dmin = float(dpos.min()) if dpos.size else 1.0
        self._scale = max(dmax, 1.0)
        self._F = _drift_basis(S, self.drift, self._centre, self._scale)
        p = self._F.shape[1]
        need = p + 1 if self.fixed_params is not None else p + 2
        if self._n < need:
            raise ValueError(f"{self.name} needs at least {need} observations, got {self._n}")
        info = FitInfo()

        if self.nugget == "fit":
            self._mode = "profile"
        elif float(self.nugget) == 0.0:
            self._mode, self._g_fixed = "profile", 0.0
        else:
            self._mode, self._tau2_fixed = "fixed", float(self.nugget) / self._ysd**2

        self._n_core = 1 if (self._mode == "profile" and self.nugget != "fit") else 2
        if self.fixed_params is not None:
            ell = float(self.fixed_params["range"])
            if self.anisotropy:
                self._aniso = (
                    float(self.fixed_params.get("angle", 0.0)),
                    float(self.fixed_params.get("ratio", 1.0)),
                )
            s2 = float(self.fixed_params["sill"]) / self._ysd**2
            tau2 = float(self.fixed_params.get("nugget", 0.0)) / self._ysd**2
            info.message = "fixed hyper-parameters"
        else:
            lo_l, hi_l = np.log(0.25 * dmin), np.log(5.0 * dmax)
            bounds: list[tuple[float, float]] = [(lo_l, hi_l)]
            start = [np.log(0.3 * dmax)]
            if self._mode == "profile" and self.nugget == "fit":
                bounds.append((np.log(1e-6), np.log(10.0)))
                start.append(np.log(0.1))
            elif self._mode == "fixed":
                bounds.append((np.log(1e-4), np.log(1e2)))
                start.append(0.0)
            n_core = len(start)
            if self.anisotropy:
                bounds += [(0.0, np.pi), (np.log(0.1), 0.0)]
                starts = [
                    np.array([*start, a, np.log(0.5)]) for a in (0.0, np.pi / 3, 2 * np.pi / 3)
                ]
                start = list(starts[0])
            else:
                starts = [np.array(start)]
            if (
                self.warm_start
                and self._last_theta is not None
                and len(self._last_theta) == len(start)
            ):
                starts.append(
                    np.clip(self._last_theta, [b[0] for b in bounds], [b[1] for b in bounds])
                )
            for _ in range(self.n_restarts):
                starts.append(np.array([self._rng.uniform(lo, hi) for lo, hi in bounds]))
            best: Any = None
            fails, msgs = 0, []
            for x0 in starts:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    res = minimize(self._neg_loglik, x0, method="L-BFGS-B", bounds=bounds)
                if not res.success or not np.isfinite(res.fun) or res.fun >= 1e24:
                    fails += 1
                    msgs.append(str(res.message))
                if np.isfinite(res.fun) and res.fun < 1e24 and (best is None or res.fun < best.fun):
                    best = res
            info.n_starts, info.n_failed_starts = len(starts), fails
            if best is None:
                info.converged, info.fallback = False, True
                info.message = "all optimiser starts failed; fallback hyper-parameters used"
                theta = np.array(start)
            else:
                theta = best.x
                info.converged = bool(best.success)
                info.objective = float(best.fun)
                info.message = str(best.message) if not best.success else "ok"
                # boundary diagnostics for range / nugget only (angle is periodic and
                # ratio = 1 simply means "isotropic"), so it stays comparable with OK
                info.at_bound = bool(
                    any(
                        abs(t - b) < 1e-6
                        for t, bd in zip(theta[:n_core], bounds[:n_core], strict=True)
                        for b in bd
                    )
                )
            self._last_theta = np.asarray(theta, dtype=float)
            ell = float(np.exp(theta[0]))
            self._aniso = self._theta_aniso(np.asarray(theta, dtype=float))
            if self._mode == "profile":
                g = float(np.exp(theta[1])) if self.nugget == "fit" else self._g_fixed
                V = self._corr(S, None, ell) + (g + self._min_g()) * np.eye(self._n)
                Lc = cholesky(V, lower=True)
                VF = cho_solve((Lc, True), self._F)
                beta = np.linalg.solve(self._F.T @ VF, VF.T @ self._y)
                r = self._y - self._F @ beta
                q = float(r @ cho_solve((Lc, True), r))
                s2 = q / ((self._n - p) if self.method == "reml" else self._n)
                tau2 = g * s2
            else:
                s2, tau2 = float(np.exp(theta[1])), self._tau2_fixed
            if not np.isfinite(s2) or s2 <= 1e-12:
                info.converged, info.fallback = False, True
                info.message = "degenerate (near-constant) response; unit-variance fallback"
                s2, tau2 = 1.0, max(tau2, 1e-6)

        self._ell, self._s2, self._tau2 = ell, s2, tau2
        self._precompute()
        info.params = {
            "range": ell,
            "sill": s2 * self._ysd**2,
            "nugget": tau2 * self._ysd**2,
        }
        if self.anisotropy:
            info.params["anisotropy_angle"] = self._aniso[0] % 180.0
            info.params["anisotropy_ratio"] = self._aniso[1]
        info.runtime = time.perf_counter() - t0
        self.fit_info = info
        self._fitted = True
        return self

    def _precompute(self) -> None:
        n = self._n
        diag = self._tau2 + max(self._min_g() * self._s2, JITTER * self._s2)
        K = self._s2 * self._corr(self._S, None, self._ell) + diag * np.eye(n)
        self._L = cholesky(K, lower=True)
        KF = cho_solve((self._L, True), self._F)
        self._A = self._F.T @ KF
        self._Ainv = np.linalg.inv(self._A)
        self._beta = self._Ainv @ (KF.T @ self._y)
        self._alpha = cho_solve((self._L, True), self._y - self._F @ self._beta)
        self._KF = KF

    def _parts(self, S: FloatArray) -> tuple[FloatArray, FloatArray, FloatArray]:
        k = self._s2 * self._corr(S, self._S, self._ell)  # (m, n)
        v = solve_triangular(self._L, k.T, lower=True)  # (n, m)
        u = _drift_basis(S, self.drift, self._centre, self._scale).T - self._KF.T @ k.T  # (p, m)
        return k, v, u

    def _predict(self, S: FloatArray) -> tuple[FloatArray, FloatArray]:
        k, v, u = self._parts(S)
        Fs = _drift_basis(S, self.drift, self._centre, self._scale)
        mean = Fs @ self._beta + k @ self._alpha
        var = self._s2 - np.sum(v**2, 0) + np.sum(u * (self._Ainv @ u), 0)
        sd = np.sqrt(np.clip(var, 0.0, None))
        return mean * self._ysd + self._ymean, sd * self._ysd

    def posterior_cov(self, Sa: FloatArray, Sb: FloatArray | None = None) -> FloatArray:
        if not self._fitted:
            raise RuntimeError("fit first")
        _, va, ua = self._parts(Sa)
        if Sb is None:
            vb, ub, Sb_ = va, ua, Sa
        else:
            _, vb, ub = self._parts(Sb)
            Sb_ = Sb
        prior = self._s2 * self._corr(Sa, Sb_, self._ell)
        C = prior - va.T @ vb + ua.T @ self._Ainv @ ub
        return np.asarray(C * self._ysd**2)

    @property
    def noise_variance(self) -> float:
        return float(self._tau2 * self._ysd**2)

    @property
    def params(self) -> dict[str, float]:
        return dict(self.fit_info.params)


# ---------------------------------------------------------------------------
# 2-D P-spline
# ---------------------------------------------------------------------------
def _bspline_basis(x: FloatArray, lo: float, hi: float, nb: int, deg: int = 3) -> FloatArray:
    nseg = nb - deg
    h = (hi - lo) / nseg
    t = lo + h * np.arange(-deg, nseg + deg + 1)
    B = BSpline.design_matrix(np.asarray(x, dtype=float), t, deg, extrapolate=True)
    return np.asarray(B.toarray())


def _diff_penalty(k: int, order: int = 2) -> FloatArray:
    D = np.diff(np.eye(k), n=order, axis=0)
    return np.asarray(D.T @ D)


class PSpline2D(Surrogate):
    """Tensor-product cubic P-spline with anisotropic 2nd-order difference penalties.

    Smoothing parameters are chosen by GCV; uncertainty is the Bayesian
    posterior (Wahba 1983). ``domain`` should cover the prediction grid.
    """

    exact_covariance = True

    def __init__(
        self,
        n_basis: tuple[int, int] = (7, 7),
        domain: Domain | None = None,
        lambdas: tuple[float, float] | None = None,
    ) -> None:
        super().__init__()
        self.n_basis = n_basis
        self.domain = domain
        self.fixed_lambdas = lambdas
        self.name = "PSpline"

    def _basis(self, S: FloatArray) -> FloatArray:
        (x0, x1), (y0, y1) = self._dom
        Bx = _bspline_basis(S[:, 0], x0, x1, self.n_basis[0])
        By = _bspline_basis(S[:, 1], y0, y1, self.n_basis[1])
        return np.asarray((Bx[:, :, None] * By[:, None, :]).reshape(len(S), -1))

    def _solve(self, log_lam: FloatArray) -> tuple[float, FloatArray, FloatArray, float, float]:
        lx, ly = 10.0 ** log_lam[0], 10.0 ** log_lam[1]
        M = self._BtB + lx * self._Px + ly * self._Py + 1e-8 * np.eye(self._p)
        Minv = np.linalg.inv(M)
        a = Minv @ self._Bty
        edf = float(np.sum(Minv * self._BtB))
        rss = float(np.sum((self._y - self._B @ a) ** 2))
        n = len(self._y)
        gcv = n * rss / (n - edf) ** 2 if n - edf > 0.5 else np.inf
        return gcv, a, Minv, edf, rss

    def fit(self, S: FloatArray, y: FloatArray) -> PSpline2D:
        t0 = time.perf_counter()
        S, y = self._check_xy(S, y)
        if len(y) < 5:
            raise ValueError("PSpline2D needs at least 5 observations")
        if self.domain is None:
            self._dom: Domain = ((S[:, 0].min(), S[:, 0].max()), (S[:, 1].min(), S[:, 1].max()))
        else:
            self._dom = self.domain
        self._ymean = float(y.mean())
        self._y = y - self._ymean
        self._B = self._basis(S)
        self._p = self._B.shape[1]
        kx, ky = self.n_basis
        self._Px = np.kron(_diff_penalty(kx), np.eye(ky))
        self._Py = np.kron(np.eye(kx), _diff_penalty(ky))
        self._BtB = self._B.T @ self._B
        self._Bty = self._B.T @ self._y
        info = FitInfo()
        if self.fixed_lambdas is not None:
            ll = np.log10(np.asarray(self.fixed_lambdas, dtype=float))
            info.message = "fixed smoothing parameters"
        else:
            grid = np.linspace(-3, 4, 8)
            vals = [(self._solve(np.array([a, b]))[0], a, b) for a in grid for b in grid]
            g0, a0, b0 = min(vals)
            res = minimize(
                lambda z: self._solve(np.clip(z, -6, 8))[0],
                np.array([a0, b0]),
                method="Nelder-Mead",
                options={"xatol": 1e-3, "fatol": 1e-8, "maxiter": 200},
            )
            info.n_starts = 1
            if np.isfinite(res.fun) and res.fun <= g0:
                ll = np.clip(res.x, -6, 8)
                info.converged = bool(res.success)
                info.message = "ok" if res.success else str(res.message)
            elif np.isfinite(g0):
                ll = np.array([a0, b0])
                info.converged = False
                info.message = "Nelder-Mead did not improve on grid search; grid optimum used"
            else:
                ll = np.array([0.0, 0.0])
                info.converged, info.fallback = False, True
                info.message = "GCV non-finite everywhere; lambda = 1 fallback"
            info.at_bound = bool(np.any(np.abs(np.abs(ll - 1) - 7) < 1e-6))
        gcv, a, Minv, edf, rss = self._solve(ll)
        n = len(y)
        self._sigma2 = rss / max(n - edf, 1.0)
        self._alpha = a
        self._Vcoef = self._sigma2 * Minv
        info.objective = float(gcv)
        info.params = {
            "lambda_x": 10 ** ll[0],
            "lambda_y": 10 ** ll[1],
            "edf": edf,
            "sigma2": self._sigma2,
        }
        info.runtime = time.perf_counter() - t0
        self.fit_info = info
        self._fitted = True
        return self

    def _predict(self, S: FloatArray) -> tuple[FloatArray, FloatArray]:
        B = self._basis(S)
        mean = B @ self._alpha + self._ymean
        var = np.sum((B @ self._Vcoef) * B, 1)
        return mean, np.sqrt(np.clip(var, 0, None))

    def posterior_cov(self, Sa: FloatArray, Sb: FloatArray | None = None) -> FloatArray:
        Ba = self._basis(np.asarray(Sa, dtype=float))
        Bb = Ba if Sb is None else self._basis(np.asarray(Sb, dtype=float))
        return np.asarray(Ba @ self._Vcoef @ Bb.T)

    @property
    def noise_variance(self) -> float:
        return float(self._sigma2)


# ---------------------------------------------------------------------------
# Tree ensembles
# ---------------------------------------------------------------------------
class SpatialFeatures:
    """Feature map for tree models (spec §4.3): coords, oblique coords, LOO kNN features."""

    def __init__(self, domain: Domain | None = None, n_angles: int = 5, k: int = 4) -> None:
        self.domain, self.n_angles, self.k = domain, n_angles, k

    def fit(self, S: FloatArray, y: FloatArray) -> SpatialFeatures:
        self.S, self.y = np.asarray(S, float), np.asarray(y, float)
        if self.domain is None:
            self._dom: Domain = ((S[:, 0].min(), S[:, 0].max()), (S[:, 1].min(), S[:, 1].max()))
        else:
            self._dom = self.domain
        return self

    def transform(self, S: FloatArray) -> FloatArray:
        S = np.asarray(S, dtype=float)
        (x0, x1), (y0, y1) = self._dom
        u = np.column_stack(
            [(S[:, 0] - x0) / max(x1 - x0, 1e-12), (S[:, 1] - y0) / max(y1 - y0, 1e-12)]
        )
        angles = np.arange(1, self.n_angles + 1) * np.pi / (self.n_angles + 1)
        obl = u @ np.vstack([np.cos(angles), np.sin(angles)])
        D = pairwise_distance(S, self.S)
        D[D < 1e-9] = np.inf  # never use a co-located observation (LOO consistency)
        k = min(self.k, max(len(self.S) - 1, 1))
        nn = np.argsort(D, 1)[:, :k]
        dk = np.take_along_axis(D, nn, 1)
        w = 1.0 / (dk + 1e-6) ** 2
        w[~np.isfinite(dk)] = 0.0
        idw = np.sum(w * self.y[nn], 1) / np.maximum(np.sum(w, 1), 1e-300)
        dnn = np.where(np.isfinite(dk[:, 0]), dk[:, 0], 0.0)
        return np.column_stack([u, obl, idw, dnn])


class _TreeEnsemble(Surrogate):
    exact_covariance = False

    def __init__(self, domain: Domain | None, random_state: int | None) -> None:
        super().__init__()
        self.domain = domain
        self._rng = np.random.default_rng(random_state)
        self._feat = SpatialFeatures(domain)
        self._resid_var = 0.0

    @abstractmethod
    def _members(self, X: FloatArray) -> FloatArray: ...

    def committee_predictions(
        self, S: FloatArray, n_members: int = 30, rng: np.random.Generator | None = None
    ) -> FloatArray:
        return self._members(self._feat.transform(np.asarray(S, float)))

    def posterior_cov(self, Sa: FloatArray, Sb: FloatArray | None = None) -> FloatArray:
        """Ensemble-empirical covariance of member predictions (heuristic, spec §4.3)."""
        Pa = self.committee_predictions(Sa)
        Pa = Pa - Pa.mean(0)
        Pb = Pa if Sb is None else self.committee_predictions(Sb)
        if Sb is not None:
            Pb = Pb - Pb.mean(0)
        return np.asarray(Pa.T @ Pb / max(len(Pa) - 1, 1))

    @property
    def noise_variance(self) -> float:
        return float(self._resid_var)


class RandomForestSurrogate(_TreeEnsemble):
    """Random forest on spatial features; uncertainty from tree spread.

    ``uncertainty="trees"`` (default, spec) or ``"trees+oob"`` (adds OOB residual variance).
    """

    def __init__(
        self,
        n_estimators: int = 300,
        min_samples_leaf: int = 1,
        max_features: float = 0.5,
        uncertainty: str = "trees",
        domain: Domain | None = None,
        random_state: int | None = None,
    ) -> None:
        super().__init__(domain, random_state)
        self.n_estimators, self.min_samples_leaf = n_estimators, min_samples_leaf
        self.max_features, self.uncertainty = max_features, uncertainty
        self.name = "RF"

    def fit(self, S: FloatArray, y: FloatArray) -> RandomForestSurrogate:
        t0 = time.perf_counter()
        S, y = self._check_xy(S, y)
        X = self._feat.fit(S, y).transform(S)
        self._model = RandomForestRegressor(
            n_estimators=self.n_estimators,
            min_samples_leaf=self.min_samples_leaf,
            max_features=self.max_features,
            bootstrap=True,
            oob_score=True,
            random_state=int(self._rng.integers(2**31 - 1)),
            n_jobs=1,
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self._model.fit(X, y)
        oob = np.asarray(getattr(self._model, "oob_prediction_", np.full(len(y), np.nan)))
        ok = np.isfinite(oob)
        self._resid_var = float(np.mean((y[ok] - oob[ok]) ** 2)) if ok.any() else float(np.var(y))
        self.fit_info = FitInfo(
            message="ok",
            params={"oob_resid_var": self._resid_var, "n_oob": float(ok.sum())},
            runtime=time.perf_counter() - t0,
        )
        self._fitted = True
        return self

    def _members(self, X: FloatArray) -> FloatArray:
        return np.stack([t.predict(X) for t in self._model.estimators_])

    def _predict(self, S: FloatArray) -> tuple[FloatArray, FloatArray]:
        P = self._members(self._feat.transform(S))
        var = P.var(0, ddof=1)
        if self.uncertainty == "trees+oob":
            var = var + self._resid_var
        return P.mean(0), np.sqrt(var)


class GradientBoostingSurrogate(_TreeEnsemble):
    """Gradient boosting with bootstrap-ensemble (default) or quantile uncertainty."""

    def __init__(
        self,
        n_members: int = 10,
        n_estimators: int = 150,
        learning_rate: float = 0.05,
        max_depth: int = 2,
        mode: str = "ensemble",
        domain: Domain | None = None,
        random_state: int | None = None,
    ) -> None:
        super().__init__(domain, random_state)
        if mode not in ("ensemble", "quantile"):
            raise ValueError("mode must be 'ensemble' or 'quantile'")
        self.n_members, self.n_estimators = n_members, n_estimators
        self.learning_rate, self.max_depth, self.mode = learning_rate, max_depth, mode
        self.name = "GBM" if mode == "ensemble" else "GBM-Q"

    def _gbr(self, **kw: Any) -> GradientBoostingRegressor:
        return GradientBoostingRegressor(
            n_estimators=self.n_estimators,
            learning_rate=self.learning_rate,
            max_depth=self.max_depth,
            subsample=0.8,
            min_samples_leaf=2,
            random_state=int(self._rng.integers(2**31 - 1)),
            **kw,
        )

    def fit(self, S: FloatArray, y: FloatArray) -> GradientBoostingSurrogate:
        t0 = time.perf_counter()
        S, y = self._check_xy(S, y)
        X = self._feat.fit(S, y).transform(S)
        n = len(y)
        if self.mode == "ensemble":
            self._models = []
            oob_sum, oob_cnt = np.zeros(n), np.zeros(n)
            for _ in range(self.n_members):
                b = self._rng.integers(0, n, n)
                m = self._gbr().fit(X[b], y[b])
                self._models.append(m)
                out = np.setdiff1d(np.arange(n), b)
                if len(out):
                    oob_sum[out] += m.predict(X[out])
                    oob_cnt[out] += 1
            ok = oob_cnt > 0
            self._resid_var = (
                float(np.mean((y[ok] - oob_sum[ok] / oob_cnt[ok]) ** 2))
                if ok.any()
                else float(np.var(y))
            )
        else:
            self._q = {
                a: self._gbr(loss="quantile", alpha=a).fit(X, y) for a in (0.025, 0.5, 0.975)
            }
            self._resid_var = float(np.mean((y - self._q[0.5].predict(X)) ** 2))
        self.fit_info = FitInfo(
            message="ok", params={"resid_var": self._resid_var}, runtime=time.perf_counter() - t0
        )
        self._fitted = True
        return self

    def _members(self, X: FloatArray) -> FloatArray:
        if self.mode != "ensemble":
            raise NotImplementedError("committee needs mode='ensemble'")
        return np.stack([m.predict(X) for m in self._models])

    def _predict(self, S: FloatArray) -> tuple[FloatArray, FloatArray]:
        X = self._feat.transform(S)
        if self.mode == "ensemble":
            P = self._members(X)
            return P.mean(0), P.std(0, ddof=1)
        lo, med, hi = (self._q[a].predict(X) for a in (0.025, 0.5, 0.975))
        return med, np.clip(hi - lo, 0, None) / (2 * 1.959963984540054)


# ---------------------------------------------------------------------------
SURROGATES = ("ok", "uk", "uk2", "ok_aniso", "uk_aniso", "pspline", "rf", "gbm", "gbm_quantile")


def make_surrogate(
    name: str, domain: Domain | None = None, random_state: int | None = None, **kwargs: Any
) -> Surrogate:
    """Construct a surrogate by short name.

    ``ok`` ordinary kriging, ``uk``/``uk2`` universal kriging (linear/quadratic
    drift), ``ok_aniso``/``uk_aniso`` kriging with estimated geometric anisotropy,
    ``pspline``, ``rf``, ``gbm``, ``gbm_quantile``.
    """
    if name == "ok":
        return Kriging(drift="constant", random_state=random_state, **kwargs)
    if name == "uk":
        return Kriging(drift="linear", random_state=random_state, **kwargs)
    if name == "uk2":
        return Kriging(drift="quadratic", random_state=random_state, **kwargs)
    if name == "ok_aniso":
        return Kriging(drift="constant", anisotropy=True, random_state=random_state, **kwargs)
    if name == "uk_aniso":
        return Kriging(drift="linear", anisotropy=True, random_state=random_state, **kwargs)
    if name == "pspline":
        return PSpline2D(domain=domain, **kwargs)
    if name == "rf":
        return RandomForestSurrogate(domain=domain, random_state=random_state, **kwargs)
    if name == "gbm":
        return GradientBoostingSurrogate(domain=domain, random_state=random_state, **kwargs)
    if name == "gbm_quantile":
        return GradientBoostingSurrogate(
            mode="quantile", domain=domain, random_state=random_state, **kwargs
        )
    raise ValueError(f"unknown surrogate {name!r}; choose from {SURROGATES}")
