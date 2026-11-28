"""Field geometry, deterministic trends, covariance models and field simulation.

See ``docs/mathematical_specification.md`` sections 1-3.

Quick example
-------------
>>> import numpy as np
>>> from agrisoilactive.field import FieldGrid, make_scenario
>>> grid = FieldGrid(20, 10)
>>> scen = make_scenario("hotspot", grid)
>>> real = scen.simulate(np.random.default_rng(1))
>>> real.Z.shape
(200,)
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Protocol

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import LinAlgError, cholesky
from scipy.special import gamma as gamma_fn
from scipy.special import kv

FloatArray = NDArray[np.float64]
IntArray = NDArray[np.int64]

__all__ = [
    "SCENARIOS",
    "CompositeTrend",
    "CovarianceError",
    "CovarianceModel",
    "FieldGrid",
    "FieldRealization",
    "FieldScenario",
    "HomogeneousTrend",
    "HotspotTrend",
    "LinearTrend",
    "QuadraticTrend",
    "StripingTrend",
    "Trend",
    "correlation",
    "make_scenario",
    "validate_covariance",
]

KERNELS = ("exponential", "matern", "gaussian")


class CovarianceError(ValueError):
    """Raised when a covariance matrix is not finite, symmetric or strictly PD."""


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class FieldGrid:
    """Rectangular grid of ``n_rows x n_cols`` plots (row-major enumeration).

    Parameters
    ----------
    n_rows, n_cols:
        Number of plot rows (``R``) and columns (``C``).
    dx, dy:
        Plot spacing in metres along x (columns) and y (rows).
    """

    n_rows: int
    n_cols: int
    dx: float = 1.0
    dy: float = 1.0

    def __post_init__(self) -> None:
        if self.n_rows < 1 or self.n_cols < 1:
            raise ValueError("grid must have at least one row and one column")
        if self.dx <= 0 or self.dy <= 0:
            raise ValueError("plot spacing must be positive")

    @property
    def n(self) -> int:
        """Number of plots ``N = R * C``."""
        return self.n_rows * self.n_cols

    @property
    def rows(self) -> IntArray:
        """Row index (0-based) of every plot."""
        return np.repeat(np.arange(self.n_rows, dtype=np.int64), self.n_cols)

    @property
    def cols(self) -> IntArray:
        """Column index (0-based) of every plot."""
        return np.tile(np.arange(self.n_cols, dtype=np.int64), self.n_rows)

    @property
    def coords(self) -> FloatArray:
        """``(N, 2)`` array of plot centroids ``(x, y)``."""
        return np.column_stack([self.cols * self.dx, self.rows * self.dy]).astype(float)

    @property
    def extent(self) -> tuple[float, float]:
        """Maximum x and y coordinate (at least 1 to avoid division by zero)."""
        return (max((self.n_cols - 1) * self.dx, 1.0), max((self.n_rows - 1) * self.dy, 1.0))

    @property
    def diagonal(self) -> float:
        """Length of the field diagonal."""
        ex, ey = self.extent
        return float(np.hypot(ex, ey))

    def scaled(self, S: FloatArray | None = None) -> FloatArray:
        """Coordinates rescaled to ``[0, 1]^2``."""
        S = self.coords if S is None else np.asarray(S, dtype=float)
        ex, ey = self.extent
        return np.column_stack([S[:, 0] / ex, S[:, 1] / ey])

    def to_matrix(self, values: FloatArray) -> FloatArray:
        """Reshape a length-``N`` vector into an ``(R, C)`` map."""
        return np.asarray(values, dtype=float).reshape(self.n_rows, self.n_cols)

    def index(self, row: int, col: int) -> int:
        """Plot index of ``(row, col)``."""
        return int(row * self.n_cols + col)


def pairwise_distance(A: FloatArray, B: FloatArray | None = None) -> FloatArray:
    """Euclidean distance matrix between the rows of ``A`` and ``B``."""
    A = np.asarray(A, dtype=float)
    B = A if B is None else np.asarray(B, dtype=float)
    d2 = np.sum(A**2, 1)[:, None] + np.sum(B**2, 1)[None, :] - 2.0 * A @ B.T
    return np.sqrt(np.maximum(d2, 0.0))


# ---------------------------------------------------------------------------
# Trends
# ---------------------------------------------------------------------------
class Trend(Protocol):
    """A deterministic trend ``f(s)`` evaluated on a grid."""

    def __call__(self, grid: FieldGrid) -> FloatArray: ...


@dataclass(frozen=True)
class HomogeneousTrend:
    """``f = 0``."""

    def __call__(self, grid: FieldGrid) -> FloatArray:
        return np.zeros(grid.n)


@dataclass(frozen=True)
class LinearTrend:
    """Planar fertility gradient of total amplitude ``amplitude`` in direction ``angle_deg``."""

    amplitude: float = 4.0
    angle_deg: float = 0.0

    def __call__(self, grid: FieldGrid) -> FloatArray:
        u = grid.scaled() - 0.5
        a = np.deg2rad(self.angle_deg)
        return np.asarray(self.amplitude * (u[:, 0] * np.cos(a) + u[:, 1] * np.sin(a)))


@dataclass(frozen=True)
class QuadraticTrend:
    """Bowl/dome ``a[(x-cx)^2 + (y-cy)^2]`` on the unit square, centred to mean zero."""

    amplitude: float = 4.0
    center: tuple[float, float] = (0.5, 0.5)

    def __call__(self, grid: FieldGrid) -> FloatArray:
        u = grid.scaled()
        f = self.amplitude * ((u[:, 0] - self.center[0]) ** 2 + (u[:, 1] - self.center[1]) ** 2)
        return np.asarray(f - f.mean())


@dataclass(frozen=True)
class StripingTrend:
    """Row/column striping, e.g. from past tillage or fertiliser-spreader passes."""

    row_amplitude: float = 1.0
    col_amplitude: float = 0.0
    row_period: float = 4.0
    col_period: float = 4.0

    def __call__(self, grid: FieldGrid) -> FloatArray:
        return np.asarray(
            self.row_amplitude * np.sin(2 * np.pi * grid.rows / self.row_period)
            + self.col_amplitude * np.sin(2 * np.pi * grid.cols / self.col_period)
        )


@dataclass(frozen=True)
class HotspotTrend:
    """Sum of Gaussian bumps (manure heaps, old field boundaries, wet patches).

    ``centers`` are in unit-square coordinates, ``widths`` in plot units.
    """

    centers: tuple[tuple[float, float], ...] = ((0.25, 0.7), (0.75, 0.25))
    heights: tuple[float, ...] = (6.0, 4.0)
    widths: tuple[float, ...] = (1.5, 2.0)

    def __post_init__(self) -> None:
        if not (len(self.centers) == len(self.heights) == len(self.widths)):
            raise ValueError("centers, heights and widths must have equal length")

    def __call__(self, grid: FieldGrid) -> FloatArray:
        S = grid.coords
        ex, ey = grid.extent
        f = np.zeros(grid.n)
        for (cx, cy), h, w in zip(self.centers, self.heights, self.widths, strict=True):
            c = np.array([cx * ex, cy * ey])
            f += h * np.exp(-np.sum((S - c) ** 2, 1) / (2.0 * w**2))
        return f


@dataclass(frozen=True)
class CompositeTrend:
    """Sum of several trends."""

    parts: tuple[Trend, ...] = ()

    def __call__(self, grid: FieldGrid) -> FloatArray:
        f = np.zeros(grid.n)
        for p in self.parts:
            f += p(grid)
        return f


# ---------------------------------------------------------------------------
# Covariance
# ---------------------------------------------------------------------------
def _matern_bessel(h: FloatArray, nu: float) -> FloatArray:
    h = np.asarray(h, dtype=float)
    out = np.ones_like(h)
    pos = h > 0
    t = np.sqrt(2.0 * nu) * h[pos]
    out[pos] = (2.0 ** (1.0 - nu) / gamma_fn(nu)) * t**nu * kv(nu, t)
    return out


def correlation(h: FloatArray, kernel: str = "matern", nu: float = 1.5) -> FloatArray:
    """Isotropic correlation ``rho(h)`` at scaled distance ``h = d / range``.

    Closed forms are used for Matérn ``nu in {0.5, 1.5, 2.5}``; any other
    ``nu > 0`` uses the modified Bessel function.
    """
    h = np.abs(np.asarray(h, dtype=float))
    if kernel == "exponential" or (kernel == "matern" and nu == 0.5):
        return np.exp(-h)
    if kernel == "gaussian":
        return np.exp(-0.5 * h**2)
    if kernel != "matern":
        raise ValueError(f"unknown kernel {kernel!r}; choose from {KERNELS}")
    if nu <= 0:
        raise ValueError("Matérn smoothness nu must be positive")
    if nu == 1.5:
        a = np.sqrt(3.0) * h
        return (1.0 + a) * np.exp(-a)
    if nu == 2.5:
        a = np.sqrt(5.0) * h
        return (1.0 + a + a**2 / 3.0) * np.exp(-a)
    return _matern_bessel(h, nu)


def anisotropic_transform(S: FloatArray, angle_deg: float, ratio: float) -> FloatArray:
    """Map coordinates so that geometric anisotropy becomes isotropy (spec §3.2)."""
    if not 0 < ratio <= 1:
        raise ValueError("anisotropy ratio must lie in (0, 1]")
    a = np.deg2rad(angle_deg)
    rot = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])  # R(-theta)
    T = np.diag([1.0, 1.0 / ratio]) @ rot
    return np.asarray(S, dtype=float) @ T.T


@dataclass(frozen=True)
class CovarianceModel:
    """Covariance of the spatial process ``eta`` (spec §3).

    Parameters
    ----------
    kernel:
        ``"exponential"``, ``"matern"`` or ``"gaussian"``.
    sill:
        Marginal variance ``sigma_0^2`` (before the variance regime).
    range_:
        Correlation length ``ell`` in coordinate units.
    nu:
        Matérn smoothness (ignored for the other kernels).
    nugget:
        Variance added to the diagonal of the process itself (micro-scale
        variation). The Gaussian kernel always gets at least ``1e-8 * sill``.
    anisotropy_angle, anisotropy_ratio:
        Geometric anisotropy (major-axis angle in degrees, minor/major ratio).
    variance_slope, range_slope:
        Nonstationary regimes ``sigma(s)``, ``ell(s)`` (exponential in x, spec §3.3).
    """

    kernel: str = "matern"
    sill: float = 1.0
    range_: float = 4.0
    nu: float = 1.5
    nugget: float = 0.0
    anisotropy_angle: float = 0.0
    anisotropy_ratio: float = 1.0
    variance_slope: float = 0.0
    range_slope: float = 0.0

    def __post_init__(self) -> None:
        if self.kernel not in KERNELS:
            raise ValueError(f"unknown kernel {self.kernel!r}; choose from {KERNELS}")
        if self.sill <= 0 or self.range_ <= 0:
            raise ValueError("sill and range must be positive")
        if self.nugget < 0:
            raise ValueError("nugget must be non-negative")

    @property
    def nugget_guard(self) -> float:
        """Effective diagonal guard ``max(nugget, 1e-8 sill)`` for the Gaussian kernel."""
        if self.kernel == "gaussian":
            return max(self.nugget, 1e-8 * self.sill)
        return self.nugget

    def _local(self, S: FloatArray, grid: FieldGrid | None) -> tuple[FloatArray, FloatArray]:
        """Local standard deviation and range at each location."""
        xt: FloatArray
        if grid is None:
            xt = np.full(len(S), 0.5)
        else:
            xt = S[:, 0] / grid.extent[0]
        sd = np.sqrt(self.sill) * np.exp(self.variance_slope * (xt - 0.5))
        ell = self.range_ * np.exp(self.range_slope * (xt - 0.5))
        return sd, ell

    def matrix(
        self,
        S1: FloatArray,
        S2: FloatArray | None = None,
        grid: FieldGrid | None = None,
        add_nugget: bool = True,
    ) -> FloatArray:
        """Covariance matrix between location sets ``S1`` and ``S2``.

        ``grid`` is needed only for the nonstationary regimes (to scale x).
        The nugget is added only when ``S2 is None`` (same set).
        """
        S1 = np.asarray(S1, dtype=float)
        same = S2 is None
        S2a = S1 if S2 is None else np.asarray(S2, dtype=float)
        T1 = anisotropic_transform(S1, self.anisotropy_angle, self.anisotropy_ratio)
        T2 = anisotropic_transform(S2a, self.anisotropy_angle, self.anisotropy_ratio)
        d = pairwise_distance(T1, T2)
        sd1, l1 = self._local(S1, grid)
        sd2, l2 = self._local(S2a, grid)
        if self.range_slope == 0.0:
            rho = correlation(d / self.range_, self.kernel, self.nu)
        else:  # Paciorek-Schervish (d = 2)
            ls = l1[:, None] ** 2 + l2[None, :] ** 2
            pref = 2.0 * l1[:, None] * l2[None, :] / ls
            rho = pref * correlation(np.sqrt(2.0) * d / np.sqrt(ls), self.kernel, self.nu)
        K = sd1[:, None] * sd2[None, :] * rho
        if same:
            K = 0.5 * (K + K.T)
            if add_nugget and self.nugget_guard > 0:
                K = K + self.nugget_guard * np.eye(len(S1))
        return np.asarray(K)


def validate_covariance(K: FloatArray, sym_tol: float = 1e-10, pd_tol: float = 1e-14) -> FloatArray:
    """Check finiteness, symmetry and strict positive definiteness (spec §3.4).

    Returns the lower Cholesky factor ``L`` with ``K = L L^T``.

    Raises
    ------
    CovarianceError
        If any check fails. Nothing is silently regularised.
    """
    K = np.asarray(K, dtype=float)
    if K.ndim != 2 or K.shape[0] != K.shape[1]:
        raise CovarianceError(f"covariance must be square, got shape {K.shape}")
    if not np.all(np.isfinite(K)):
        raise CovarianceError("covariance contains non-finite entries")
    scale = float(np.max(np.abs(K))) if K.size else 1.0
    asym = float(np.max(np.abs(K - K.T))) if K.size else 0.0
    if asym > sym_tol * max(scale, 1e-300):
        raise CovarianceError(f"covariance not symmetric (max |K-K'| = {asym:.3e})")
    try:
        L = cholesky(K, lower=True, check_finite=False)
    except LinAlgError as exc:
        raise CovarianceError(f"Cholesky failed: matrix is not positive definite ({exc})") from exc
    dmin = float(np.min(np.diag(L)) ** 2)
    if dmin <= pd_tol * float(np.max(np.diag(K))):
        raise CovarianceError(
            f"covariance numerically singular (min pivot {dmin:.3e}); add a nugget guard"
        )
    return np.asarray(L)


# ---------------------------------------------------------------------------
# Scenarios & simulation
# ---------------------------------------------------------------------------
@dataclass
class FieldRealization:
    """One simulated field: latent ``Z``, its components and lab-noise ``eps``."""

    grid: FieldGrid
    Z: FloatArray
    trend: FloatArray
    eta: FloatArray
    eps: FloatArray
    mu: float
    sigma_lab: float

    @property
    def y(self) -> FloatArray:
        """Noisy laboratory measurement for every plot (revealed only when sampled)."""
        return self.Z + self.eps

    def observe(self, idx: IntArray) -> FloatArray:
        """Measured values ``y`` at plot indices ``idx``."""
        return self.y[np.asarray(idx, dtype=np.int64)]


@dataclass
class FieldScenario:
    """Complete data-generating process ``Z = mu + f + eta``, ``y = Z + eps``."""

    grid: FieldGrid
    name: str = "custom"
    mu: float = 25.0
    trend: Trend = field(default_factory=HomogeneousTrend)
    covariance: CovarianceModel = field(default_factory=CovarianceModel)
    sigma_lab: float = 0.5
    _chol: FloatArray | None = field(default=None, init=False, repr=False)

    def covariance_matrix(self) -> FloatArray:
        """``N x N`` covariance of ``eta`` on the grid."""
        return self.covariance.matrix(self.grid.coords, grid=self.grid)

    def cholesky(self) -> FloatArray:
        """Validated (cached) Cholesky factor of the grid covariance."""
        if self._chol is None:
            self._chol = validate_covariance(self.covariance_matrix())
        return self._chol

    def simulate(self, rng: np.random.Generator) -> FieldRealization:
        """Draw one realisation. Uses exactly ``2N`` standard normals from ``rng``."""
        L = self.cholesky()
        n = self.grid.n
        z = rng.standard_normal(n)
        e = rng.standard_normal(n)
        eta = L @ z
        f = np.asarray(self.trend(self.grid), dtype=float)
        Z = self.mu + f + eta
        return FieldRealization(
            grid=self.grid,
            Z=Z,
            trend=f,
            eta=eta,
            eps=self.sigma_lab * e,
            mu=self.mu,
            sigma_lab=self.sigma_lab,
        )


SCENARIOS = (
    "homogeneous",
    "linear_gradient",
    "quadratic",
    "striped",
    "hotspot",
    "anisotropic_matern",
    "nonstationary",
)


def make_scenario(name: str, grid: FieldGrid, sigma_lab: float = 0.5) -> FieldScenario:
    """Pre-defined, documented benchmark scenarios.

    ===================== ======================================================
    name                  description
    ===================== ======================================================
    homogeneous           stationary Matérn-3/2, no trend
    linear_gradient       strong planar gradient + weak Matérn-3/2 noise
    quadratic             dome-shaped trend + Matérn-3/2
    striped               row striping (period 4) + Matérn-3/2
    hotspot               two sharp Gaussian hotspots + exponential process
    anisotropic_matern    Matérn-5/2, range ratio 0.3 at 30 degrees
    nonstationary         variance and range increasing across the field
    ===================== ======================================================
    """
    cov15 = CovarianceModel("matern", sill=1.0, range_=3.0, nu=1.5)
    table: dict[str, tuple[Trend, CovarianceModel]] = {
        "homogeneous": (HomogeneousTrend(), CovarianceModel("matern", 2.0, 4.0, 1.5)),
        "linear_gradient": (LinearTrend(amplitude=6.0, angle_deg=60.0), cov15),
        "quadratic": (QuadraticTrend(amplitude=8.0), cov15),
        "striped": (StripingTrend(row_amplitude=1.5, row_period=4.0), cov15),
        "hotspot": (HotspotTrend(), CovarianceModel("exponential", 0.8, 3.0)),
        "anisotropic_matern": (
            HomogeneousTrend(),
            CovarianceModel(
                "matern", 2.0, 8.0, 2.5, nugget=1e-6, anisotropy_angle=30.0, anisotropy_ratio=0.3
            ),
        ),
        "nonstationary": (
            HomogeneousTrend(),
            CovarianceModel("matern", 1.5, 3.0, 1.5, variance_slope=1.2, range_slope=1.0),
        ),
    }
    if name not in table:
        raise ValueError(f"unknown scenario {name!r}; choose from {SCENARIOS}")
    trend, cov = table[name]
    return FieldScenario(grid=grid, name=name, trend=trend, covariance=cov, sigma_lab=sigma_lab)
