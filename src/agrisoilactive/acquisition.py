"""Active-learning acquisition functions with greedy batch-q selection (spec §6).

Each acquisition is a callable object::

    result = acq.select(surrogate, grid, sampled, q, rng)
    result.indices   # q new, unique plot indices (not in ``sampled``)
    result.scores    # acquisition surface for the first pick (NaN at sampled plots)

>>> from agrisoilactive.acquisition import get_acquisition
>>> acq = get_acquisition("imse")
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray

from .field import FieldGrid, FloatArray, IntArray, pairwise_distance
from .surrogates import Surrogate

__all__ = [
    "ACQUISITIONS",
    "IMSE",
    "Acquisition",
    "AcquisitionResult",
    "HybridSpaceFilling",
    "MaxVariance",
    "MutualInformation",
    "QueryByCommittee",
    "RandomAcquisition",
    "condition_cov",
    "get_acquisition",
    "imse_reduction",
]


@dataclass
class AcquisitionResult:
    """Indices chosen (in pick order) and the first-pick acquisition surface."""

    indices: IntArray
    scores: FloatArray
    name: str


def condition_cov(C: FloatArray, c: int, tau2: float) -> FloatArray:
    """Posterior covariance after a noisy observation at index ``c`` (rank-1 update)."""
    col = C[:, c].copy()
    return C - np.outer(col, col) / (C[c, c] + tau2)


def imse_reduction(C: FloatArray, cand: IntArray, tau2: float) -> FloatArray:
    """``Delta(c) = sum_g C[g, c]^2 / (C[c, c] + tau2)`` for each candidate (spec §6.2)."""
    Cc = C[:, cand]
    return np.asarray(np.sum(Cc**2, 0) / (np.diag(C)[cand] + tau2))


def _tau2(surrogate: Surrogate, C: FloatArray) -> float:
    scale = float(np.mean(np.diag(C))) if C.size else 1.0
    return max(float(surrogate.noise_variance), 1e-8 * max(scale, 1e-12))


def _full(grid: FieldGrid, cand: IntArray, values: FloatArray) -> FloatArray:
    out = np.full(grid.n, np.nan)
    out[cand] = values
    return out


def _penalised_topq(
    grid: FieldGrid, cand: IntArray, score: FloatArray, q: int, radius: float
) -> IntArray:
    """Greedy top-q with local penalisation (exclusion radius); relax if exhausted."""
    S = grid.coords
    chosen: list[int] = []
    alive: NDArray[np.bool_] = np.ones(len(cand), dtype=bool)
    for _ in range(q):
        if not alive.any():  # radius too large: drop exclusion but keep uniqueness
            alive = ~np.isin(cand, chosen)
        k = int(np.flatnonzero(alive)[np.argmax(score[alive])])
        chosen.append(int(cand[k]))
        alive[k] = False
        alive &= pairwise_distance(S[cand], S[[cand[k]]])[:, 0] >= radius
    return np.asarray(chosen, dtype=np.int64)


class Acquisition(ABC):
    """Base class; subclasses implement :meth:`select`."""

    name = "acquisition"
    needs_covariance = False

    @abstractmethod
    def select(
        self,
        surrogate: Surrogate,
        grid: FieldGrid,
        sampled: IntArray,
        q: int,
        rng: np.random.Generator,
    ) -> AcquisitionResult: ...

    @staticmethod
    def candidates(grid: FieldGrid, sampled: IntArray) -> IntArray:
        mask = np.ones(grid.n, dtype=bool)
        mask[np.asarray(sampled, dtype=np.int64)] = False
        return np.flatnonzero(mask).astype(np.int64)

    @staticmethod
    def _radius(grid: FieldGrid, n_sampled: int, q: int) -> float:
        return grid.diagonal / np.sqrt(2.0 * max(n_sampled + q, 1))

    def _validate(self, grid: FieldGrid, sampled: IntArray, q: int) -> IntArray:
        cand = self.candidates(grid, sampled)
        if q < 1:
            raise ValueError("batch size q must be >= 1")
        if q > len(cand):
            raise ValueError(f"q={q} exceeds the {len(cand)} unsampled plots")
        return cand


class MaxVariance(Acquisition):
    """ALM (MacKay 1992). Batch: exact conditioning when covariance is model-exact."""

    name = "variance"

    def select(
        self,
        surrogate: Surrogate,
        grid: FieldGrid,
        sampled: IntArray,
        q: int,
        rng: np.random.Generator,
    ) -> AcquisitionResult:
        cand = self._validate(grid, sampled, q)
        if surrogate.exact_covariance:
            C = surrogate.posterior_cov(grid.coords)
            tau2 = _tau2(surrogate, C)
            first = np.diag(C)[cand].copy()
            chosen: list[int] = []
            alive = cand.copy()
            for _ in range(q):
                c = int(alive[np.argmax(np.diag(C)[alive])])
                chosen.append(c)
                C = condition_cov(C, c, tau2)
                alive = alive[alive != c]
            return AcquisitionResult(
                np.asarray(chosen, np.int64), _full(grid, cand, first), self.name
            )
        _, sd = surrogate.predict(grid.coords[cand], return_std=True)
        var = sd**2
        idx = _penalised_topq(grid, cand, var, q, self._radius(grid, len(sampled), q))
        return AcquisitionResult(idx, _full(grid, cand, var), self.name)


class IMSE(Acquisition):
    """Integrated MSE / ALC (Cohn 1996) over the whole field, greedy batch."""

    name = "imse"
    needs_covariance = True

    def select(
        self,
        surrogate: Surrogate,
        grid: FieldGrid,
        sampled: IntArray,
        q: int,
        rng: np.random.Generator,
    ) -> AcquisitionResult:
        cand = self._validate(grid, sampled, q)
        C = surrogate.posterior_cov(grid.coords)
        tau2 = _tau2(surrogate, C)
        chosen: list[int] = []
        alive = cand.copy()
        first: FloatArray | None = None
        for _ in range(q):
            red = imse_reduction(C, alive, tau2)
            if first is None:
                first = red
            c = int(alive[np.argmax(red)])
            chosen.append(c)
            C = condition_cov(C, c, tau2)
            alive = alive[alive != c]
        assert first is not None
        return AcquisitionResult(np.asarray(chosen, np.int64), _full(grid, cand, first), self.name)


class MutualInformation(Acquisition):
    """Mutual-information criterion of Krause, Singh & Guestrin (2008)."""

    name = "mi"
    needs_covariance = True

    @staticmethod
    def _delta(C: FloatArray, alive: IntArray, tau2: float) -> FloatArray:
        Sig = C[np.ix_(alive, alive)] + tau2 * np.eye(len(alive))
        jitter = 1e-10 * float(np.mean(np.diag(Sig)))
        for _ in range(6):
            try:
                L = np.linalg.cholesky(Sig + jitter * np.eye(len(alive)))
                break
            except np.linalg.LinAlgError:
                jitter *= 100.0
        else:  # pragma: no cover - extremely ill-conditioned
            return np.asarray(np.diag(C)[alive])
        Linv = np.linalg.inv(L)
        prec_diag = np.sum(Linv**2, 0)
        return np.asarray((np.diag(C)[alive] + tau2) * prec_diag)

    def select(
        self,
        surrogate: Surrogate,
        grid: FieldGrid,
        sampled: IntArray,
        q: int,
        rng: np.random.Generator,
    ) -> AcquisitionResult:
        cand = self._validate(grid, sampled, q)
        C = surrogate.posterior_cov(grid.coords)
        tau2 = _tau2(surrogate, C)
        chosen: list[int] = []
        alive = cand.copy()
        first: FloatArray | None = None
        for _ in range(q):
            if len(alive) == 1:
                chosen.append(int(alive[0]))
                break
            d = self._delta(C, alive, tau2)
            if first is None:
                first = d
            c = int(alive[np.argmax(d)])
            chosen.append(c)
            C = condition_cov(C, c, tau2)
            alive = alive[alive != c]
        scores = _full(grid, cand, first) if first is not None else np.full(grid.n, np.nan)
        return AcquisitionResult(np.asarray(chosen, np.int64), scores, self.name)


class QueryByCommittee(Acquisition):
    """Committee disagreement (variance of member predictions), penalised batch."""

    name = "qbc"

    def __init__(self, n_members: int = 30) -> None:
        self.n_members = n_members

    def select(
        self,
        surrogate: Surrogate,
        grid: FieldGrid,
        sampled: IntArray,
        q: int,
        rng: np.random.Generator,
    ) -> AcquisitionResult:
        cand = self._validate(grid, sampled, q)
        P = surrogate.committee_predictions(grid.coords[cand], self.n_members, rng)
        dis = P.var(0, ddof=1)
        idx = _penalised_topq(grid, cand, dis, q, self._radius(grid, len(sampled), q))
        return AcquisitionResult(idx, _full(grid, cand, dis), self.name)


class HybridSpaceFilling(Acquisition):
    """``(1-w) var/max(var) + w dist/max(dist)`` (spec §6.5); greedy batch with updates."""

    name = "hybrid"

    def __init__(self, weight: float = 0.5) -> None:
        if not 0 <= weight <= 1:
            raise ValueError("weight must lie in [0, 1]")
        self.weight = weight

    def select(
        self,
        surrogate: Surrogate,
        grid: FieldGrid,
        sampled: IntArray,
        q: int,
        rng: np.random.Generator,
    ) -> AcquisitionResult:
        cand = self._validate(grid, sampled, q)
        S = grid.coords
        exact = surrogate.exact_covariance
        if exact:
            C = surrogate.posterior_cov(S)
            tau2 = _tau2(surrogate, C)
            var = np.diag(C).copy()
        else:
            _, sd = surrogate.predict(S, return_std=True)
            var = sd**2
        pts = np.asarray(sampled, dtype=np.int64)
        dist = pairwise_distance(S, S[pts]).min(1) if len(pts) else np.ones(grid.n)
        chosen: list[int] = []
        alive = cand.copy()
        first: FloatArray | None = None
        for _ in range(q):
            v, d = var[alive], dist[alive]
            a = (1 - self.weight) * v / max(v.max(), 1e-300) + self.weight * d / max(
                d.max(), 1e-300
            )
            if first is None:
                first = a
            c = int(alive[np.argmax(a)])
            chosen.append(c)
            dist = np.minimum(dist, pairwise_distance(S, S[[c]])[:, 0])
            if exact:
                C = condition_cov(C, c, tau2)
                var = np.diag(C).copy()
            alive = alive[alive != c]
        assert first is not None
        return AcquisitionResult(np.asarray(chosen, np.int64), _full(grid, cand, first), self.name)


class RandomAcquisition(Acquisition):
    """Sequential random sampling (a reference point for adaptive learning curves)."""

    name = "random"

    def select(
        self,
        surrogate: Surrogate,
        grid: FieldGrid,
        sampled: IntArray,
        q: int,
        rng: np.random.Generator,
    ) -> AcquisitionResult:
        cand = self._validate(grid, sampled, q)
        idx = rng.choice(cand, size=q, replace=False).astype(np.int64)
        return AcquisitionResult(idx, _full(grid, cand, np.zeros(len(cand))), self.name)


ACQUISITIONS = ("variance", "imse", "mi", "qbc", "hybrid", "random")


def get_acquisition(name: str, **kwargs: Any) -> Acquisition:
    """Construct an acquisition function by name."""
    table: dict[str, type[Acquisition]] = {
        "variance": MaxVariance,
        "imse": IMSE,
        "mi": MutualInformation,
        "qbc": QueryByCommittee,
        "hybrid": HybridSpaceFilling,
        "random": RandomAcquisition,
    }
    if name not in table:
        raise ValueError(f"unknown acquisition {name!r}; choose from {ACQUISITIONS}")
    return table[name](**kwargs)
