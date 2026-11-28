"""Static (non-adaptive) sampling designs (spec §5).

Every design has the signature ``design(grid, n, rng, exclude=None) -> indices``
and returns exactly ``n`` unique plot indices that are not in ``exclude``.

>>> import numpy as np
>>> from agrisoilactive.field import FieldGrid
>>> from agrisoilactive.baselines import get_design
>>> idx = get_design("maximin")(FieldGrid(20, 10), 25, np.random.default_rng(0))
>>> len(set(idx.tolist()))
25
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from .field import FieldGrid, FloatArray, IntArray, pairwise_distance

__all__ = [
    "DESIGNS",
    "get_design",
    "latin_hypercube",
    "maximin",
    "maximin_pairs",
    "min_distance",
    "simple_random",
    "stratified",
    "systematic",
]

Design = Callable[..., IntArray]


def _available(grid: FieldGrid, exclude: IntArray | None) -> IntArray:
    mask = np.ones(grid.n, dtype=bool)
    if exclude is not None and len(exclude):
        mask[np.asarray(exclude, dtype=np.int64)] = False
    return np.flatnonzero(mask).astype(np.int64)


def _check(grid: FieldGrid, n: int, avail: IntArray) -> None:
    if n < 0:
        raise ValueError("sample size must be non-negative")
    if n > len(avail):
        raise ValueError(f"requested {n} plots but only {len(avail)} are available")


def _snap_unique(
    grid: FieldGrid, targets: FloatArray, avail: IntArray, rng: np.random.Generator
) -> IntArray:
    """Assign each target point to the nearest *unused* available plot (random order)."""
    S = grid.coords[avail]
    D = pairwise_distance(targets, S)
    used = np.zeros(len(avail), dtype=bool)
    out = np.empty(len(targets), dtype=np.int64)
    for t in rng.permutation(len(targets)):
        d = np.where(used, np.inf, D[t])
        k = int(np.argmin(d))
        used[k] = True
        out[t] = avail[k]
    return out


def simple_random(
    grid: FieldGrid, n: int, rng: np.random.Generator, exclude: IntArray | None = None
) -> IntArray:
    """Simple random sampling without replacement."""
    avail = _available(grid, exclude)
    _check(grid, n, avail)
    return np.sort(rng.choice(avail, size=n, replace=False)).astype(np.int64)


def _lattice_shape(grid: FieldGrid, n: int) -> tuple[int, int]:
    """Smallest ``nr x nc >= n`` with ``nr/nc`` close to the field aspect ratio."""
    best: tuple[float, int, int] | None = None
    for nr in range(1, grid.n_rows + 1):
        nc = int(np.ceil(n / nr))
        if nc > grid.n_cols:
            continue
        waste = nr * nc - n
        aspect = abs(np.log((nr / nc) / (grid.n_rows / grid.n_cols)))
        score = waste + 2.0 * aspect
        if best is None or score < best[0]:
            best = (score, nr, nc)
    if best is None:
        return grid.n_rows, grid.n_cols
    return best[1], best[2]


def systematic(
    grid: FieldGrid, n: int, rng: np.random.Generator, exclude: IntArray | None = None
) -> IntArray:
    """Systematic (regular lattice) sample with a random start.

    If the lattice has more than ``n`` points, surplus points are dropped at
    random; points colliding with ``exclude`` are snapped to the nearest free plot.
    """
    avail = _available(grid, exclude)
    _check(grid, n, avail)
    if n == 0:
        return np.empty(0, dtype=np.int64)
    nr, nc = _lattice_shape(grid, n)
    sr, sc = grid.n_rows / nr, grid.n_cols / nc
    off_r, off_c = rng.uniform(0, 1, size=2)
    rows = np.floor((np.arange(nr) + off_r) * sr).clip(0, grid.n_rows - 1)
    cols = np.floor((np.arange(nc) + off_c) * sc).clip(0, grid.n_cols - 1)
    rr, cc = np.meshgrid(rows, cols, indexing="ij")
    pts = np.column_stack([cc.ravel() * grid.dx, rr.ravel() * grid.dy])
    if len(pts) > n:
        pts = pts[np.sort(rng.choice(len(pts), size=n, replace=False))]
    return np.sort(_snap_unique(grid, pts, avail, rng))


def _split(total: int, parts: int) -> IntArray:
    """Integer boundaries splitting ``range(total)`` into ``parts`` near-equal pieces."""
    return np.round(np.linspace(0, total, parts + 1)).astype(np.int64)


def stratified(
    grid: FieldGrid, n: int, rng: np.random.Generator, exclude: IntArray | None = None
) -> IntArray:
    """Stratified random sampling: one plot from each of ``n`` compact strata.

    The field is cut into ``nr`` row bands, each band into a number of column
    blocks so that the total number of strata is exactly ``n``.
    """
    avail = _available(grid, exclude)
    _check(grid, n, avail)
    if n == 0:
        return np.empty(0, dtype=np.int64)
    nr, _ = _lattice_shape(grid, n)
    nr = min(nr, n, grid.n_rows)
    per_band = np.full(nr, n // nr)
    per_band[: n % nr] += 1
    rng.shuffle(per_band)
    rb = _split(grid.n_rows, nr)
    free = np.zeros(grid.n, dtype=bool)
    free[avail] = True
    chosen: list[int] = []
    for b in range(nr):
        k = int(per_band[b])
        cb = _split(grid.n_cols, min(k, grid.n_cols))
        # if a band needs more strata than columns, split the band's plots instead
        cells: list[IntArray] = []
        band_rows = np.arange(rb[b], rb[b + 1])
        if k <= grid.n_cols:
            for c in range(k):
                cols = np.arange(cb[c], cb[c + 1])
                cells.append(np.array([grid.index(r, cc) for r in band_rows for cc in cols]))
        else:
            plots = np.array([grid.index(r, cc) for r in band_rows for cc in range(grid.n_cols)])
            cells.extend(np.array_split(plots, k))
        for cell in cells:
            cand = cell[free[cell]]
            if len(cand) == 0:  # stratum fully excluded/used: borrow nearest free plot
                centre = grid.coords[cell].mean(0, keepdims=True)
                pool = np.flatnonzero(free)
                pick = int(pool[np.argmin(pairwise_distance(centre, grid.coords[pool])[0])])
            else:
                pick = int(rng.choice(cand))
            chosen.append(pick)
            free[pick] = False
    return np.sort(np.asarray(chosen, dtype=np.int64))


def min_distance(grid: FieldGrid, idx: IntArray) -> float:
    """Minimum pairwise distance of a design (``inf`` for fewer than 2 points)."""
    if len(idx) < 2:
        return float("inf")
    D = pairwise_distance(grid.coords[idx])
    np.fill_diagonal(D, np.inf)
    return float(D.min())


def maximin(
    grid: FieldGrid,
    n: int,
    rng: np.random.Generator,
    exclude: IntArray | None = None,
    n_sweeps: int = 3,
) -> IntArray:
    """Maximin space-filling design: greedy farthest-point + exchange improvement.

    Distances to ``exclude`` (already-sampled plots) count, so the design also
    spreads away from existing samples.
    """
    avail = _available(grid, exclude)
    _check(grid, n, avail)
    if n == 0:
        return np.empty(0, dtype=np.int64)
    S = grid.coords
    fixed = np.asarray(exclude if exclude is not None else [], dtype=np.int64)
    D = pairwise_distance(S)
    # greedy
    if len(fixed):
        dmin = D[np.ix_(avail, fixed)].min(1)
    else:
        dmin = np.full(len(avail), np.inf)
    sel: list[int] = []
    for _ in range(n):
        if np.all(np.isinf(dmin)):
            k = int(rng.integers(len(avail)))
        else:
            best = np.flatnonzero(dmin == dmin.max())
            k = int(rng.choice(best))
        sel.append(int(avail[k]))
        dmin = np.minimum(dmin, D[avail, avail[k]])
        dmin[k] = -np.inf
    design = np.array(sel, dtype=np.int64)

    def score(d: IntArray) -> tuple[float, float]:
        pts = np.concatenate([d, fixed])
        M = D[np.ix_(d, pts)].copy()
        M[np.arange(len(d)), np.arange(len(d))] = np.inf
        nn = M.min(1)
        return float(nn.min()), float(nn.sum())

    cur = score(design)
    in_design = np.zeros(grid.n, dtype=bool)
    in_design[design] = True
    for _ in range(n_sweeps):
        improved = False
        for i in rng.permutation(n):
            cands = avail[~in_design[avail]]
            if len(cands) == 0:
                break
            cands = rng.permutation(cands)[: min(len(cands), 60)]
            for c in cands:
                trial = design.copy()
                trial[i] = c
                sc = score(trial)
                if sc > cur:
                    in_design[design[i]] = False
                    in_design[c] = True
                    design, cur, improved = trial, sc, True
                    break
        if not improved:
            break
    return np.sort(design)


def latin_hypercube(
    grid: FieldGrid, n: int, rng: np.random.Generator, exclude: IntArray | None = None
) -> IntArray:
    """Latin hypercube sample in the unit square, snapped to unique free plots."""
    avail = _available(grid, exclude)
    _check(grid, n, avail)
    if n == 0:
        return np.empty(0, dtype=np.int64)
    u = np.column_stack([(rng.permutation(n) + rng.uniform(size=n)) / n for _ in range(2)])
    ex, ey = grid.extent
    pts = np.column_stack([u[:, 0] * ex, u[:, 1] * ey])
    return np.sort(_snap_unique(grid, pts, avail, rng))


def maximin_pairs(
    grid: FieldGrid,
    n: int,
    rng: np.random.Generator,
    exclude: IntArray | None = None,
    pair_fraction: float = 0.2,
) -> IntArray:
    """Maximin design in which a share of the budget is spent on *close pairs*.

    ``n_pairs = round(pair_fraction * n)`` plots are placed directly next to
    (rook neighbour of) randomly chosen maximin points; the remaining
    ``n - n_pairs`` plots form the maximin core. Close pairs make the nugget
    (lab error + micro-scale variation) estimable, which space-filling designs
    alone cannot do (Diggle & Lophaven 2006; Zhu & Stein 2006).
    """
    if not 0 <= pair_fraction < 1:
        raise ValueError("pair_fraction must lie in [0, 1)")
    avail = _available(grid, exclude)
    _check(grid, n, avail)
    n_pairs = min(round(pair_fraction * n), n // 2)
    core = maximin(grid, n - n_pairs, rng, exclude=exclude)
    free = np.zeros(grid.n, dtype=bool)
    free[avail] = True
    free[core] = False
    chosen = list(core.tolist())
    for anchor in rng.permutation(core):
        if len(chosen) == n:
            break
        r, c = int(grid.rows[anchor]), int(grid.cols[anchor])
        nbrs = [
            grid.index(r + dr, c + dc)
            for dr, dc in ((0, 1), (0, -1), (1, 0), (-1, 0))
            if 0 <= r + dr < grid.n_rows and 0 <= c + dc < grid.n_cols
        ]
        nbrs = [u for u in nbrs if free[u]]
        if nbrs:
            u = int(rng.choice(nbrs))
            chosen.append(u)
            free[u] = False
    if len(chosen) < n:  # no free neighbour left: fill with random free plots
        pool = np.flatnonzero(free)
        extra = rng.choice(pool, size=n - len(chosen), replace=False)
        chosen.extend(int(u) for u in extra)
    return np.sort(np.asarray(chosen, dtype=np.int64))


DESIGNS: dict[str, Design] = {
    "srs": simple_random,
    "systematic": systematic,
    "stratified": stratified,
    "maximin": maximin,
    "lhs": latin_hypercube,
    "maximin_pairs": maximin_pairs,
}


def get_design(name: str) -> Design:
    """Look up a design by name; see :data:`DESIGNS` for the available names."""
    try:
        return DESIGNS[name]
    except KeyError as exc:
        raise ValueError(f"unknown design {name!r}; choose from {sorted(DESIGNS)}") from exc
