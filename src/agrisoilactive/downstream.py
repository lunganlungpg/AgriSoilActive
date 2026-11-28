"""Downstream experimental utility of a reconstructed fertility map (spec §7.1).

A ``v``-treatment trial is laid out on all plots of the field. The yield of
plot ``u`` is ``Y = alpha + tau_t + gamma (Z_u - mean Z) + e_u``. We compare

* **CRD**    — completely randomised design, one-way ANOVA (no map),
* **GEO**    — RCBD with compact geometric blocks of ``v`` neighbouring plots (no map),
* **ANCOVA** — CRD analysed with the map ``Zhat`` as covariate,
* **MAPBLK** — RCBD whose blocks group plots of similar ``Zhat`` (rank blocking),

and report relative efficiencies against CRD, plus the same quantities with
the true ``Z`` (the oracle upper bound).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .field import FieldGrid, FloatArray, IntArray

__all__ = [
    "TrialConfig",
    "evaluate_downstream",
    "fisher_re_correction",
    "geometric_blocks",
    "rank_blocks",
    "residual_ms",
]


@dataclass(frozen=True)
class TrialConfig:
    """Simulated field-trial settings.

    ``sigma_e`` defaults to ``0.5 * sd(Z)`` so that fertility explains ~80% of
    plot-to-plot variance when ``gamma = 1`` (a realistic, strongly
    heterogeneous site).
    """

    n_treatments: int = 4
    gamma: float = 1.0
    sigma_e: float | None = None
    treatment_effect: float = 0.5
    n_randomisations: int = 20


def residual_ms(X: FloatArray, y: FloatArray) -> tuple[float, int]:
    """Residual mean square and residual degrees of freedom of an OLS fit."""
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    df = len(y) - int(rank)
    return float(r @ r / df), df


def _onehot(labels: IntArray, drop_first: bool = True) -> FloatArray:
    levels = np.unique(labels)
    M = (labels[:, None] == levels[None, :]).astype(float)
    return M[:, 1:] if drop_first else M


def rank_blocks(values: FloatArray, block_size: int) -> IntArray:
    """Blocks of ``block_size`` plots with consecutive ranks of ``values``."""
    order = np.argsort(values, kind="stable")
    blocks = np.empty(len(values), dtype=np.int64)
    blocks[order] = np.arange(len(values)) // block_size
    return blocks


def geometric_blocks(grid: FieldGrid, block_size: int) -> IntArray:
    """Compact blocks of neighbouring plots following a serpentine path through rows."""
    path: list[int] = []
    for r in range(grid.n_rows):
        cols = range(grid.n_cols) if r % 2 == 0 else range(grid.n_cols - 1, -1, -1)
        path.extend(grid.index(r, c) for c in cols)
    blocks = np.empty(grid.n, dtype=np.int64)
    blocks[np.asarray(path)] = np.arange(grid.n) // block_size
    return blocks


def _within_block_allocation(blocks: IntArray, v: int, keys: FloatArray) -> IntArray:
    """Randomise treatments within blocks by ranking shared uniform ``keys`` (CRN:
    identical blocks always receive identical allocations)."""
    t = np.empty(len(blocks), dtype=np.int64)
    for b in np.unique(blocks):
        members = np.flatnonzero(blocks == b)
        ranks = np.argsort(np.argsort(keys[members], kind="stable"), kind="stable")
        t[members] = ranks % v
    return t


def fisher_re_correction(df_design: int, df_crd: int) -> float:
    """Fisher/Cochran-Cox degrees-of-freedom factor ``(f1+1)(f2+3) / ((f1+3)(f2+1))``."""
    f1, f2 = df_design, df_crd
    return (f1 + 1) * (f2 + 3) / ((f1 + 3) * (f2 + 1))


def evaluate_downstream(
    Z_true: FloatArray,
    Z_hat: FloatArray,
    grid: FieldGrid,
    rng: np.random.Generator,
    config: TrialConfig | None = None,
) -> dict[str, float]:
    """Relative efficiencies of map-guided designs versus CRD (and the oracle).

    Returns keys ``re_ancova``, ``re_block``, ``re_geo``, ``re_ancova_oracle``,
    ``re_block_oracle``, ``gain_ancova``, ``gain_block`` and df-corrected
    variants ``re_*_df``. All NaN if ``Z_hat`` is not finite.
    """
    cfg = config or TrialConfig()
    v, N = cfg.n_treatments, grid.n
    keys = (
        "re_ancova",
        "re_block",
        "re_geo",
        "re_ancova_oracle",
        "re_block_oracle",
        "gain_ancova",
        "gain_block",
        "re_ancova_df",
        "re_block_df",
    )
    if N % v:
        raise ValueError(f"N = {N} plots is not divisible by v = {v} treatments")
    if not np.all(np.isfinite(Z_hat)):
        return {k: float("nan") for k in keys}
    Zc = np.asarray(Z_true) - np.mean(Z_true)
    sig_e = cfg.sigma_e if cfg.sigma_e is not None else 0.5 * float(np.std(Z_true))
    tau = cfg.treatment_effect * np.arange(v)
    blk_hat, blk_true = rank_blocks(Z_hat, v), rank_blocks(Z_true, v)
    blk_geo = geometric_blocks(grid, v)
    one = np.ones((N, 1))
    ms: dict[str, list[float]] = {k: [] for k in ("crd", "anc", "anc_o", "blk", "blk_o", "geo")}
    dfs: dict[str, int] = {}

    def fit(name: str, X: FloatArray, y: FloatArray) -> None:
        m, df = residual_ms(X, y)
        ms[name].append(m)
        dfs[name] = df

    zh = (Z_hat - np.mean(Z_hat))[:, None]
    for _ in range(cfg.n_randomisations):
        e = rng.normal(0.0, sig_e, N)
        base = cfg.gamma * Zc + e
        t_crd = rng.permutation(np.arange(N) % v)
        T = _onehot(t_crd)
        y = tau[t_crd] + base
        fit("crd", np.hstack([one, T]), y)
        fit("anc", np.hstack([one, T, zh]), y)
        fit("anc_o", np.hstack([one, T, Zc[:, None]]), y)
        ukeys = rng.uniform(size=N)
        for name, blocks in (("blk", blk_hat), ("blk_o", blk_true), ("geo", blk_geo)):
            t = _within_block_allocation(blocks, v, ukeys)
            yb = tau[t] + base
            fit(name, np.hstack([one, _onehot(t), _onehot(blocks)]), yb)

    s0 = float(np.mean(ms["crd"]))

    def re(k: str) -> float:
        return s0 / float(np.mean(ms[k]))

    out = {
        "re_ancova": re("anc"),
        "re_block": re("blk"),
        "re_geo": re("geo"),
        "re_ancova_oracle": re("anc_o"),
        "re_block_oracle": re("blk_o"),
    }
    out["gain_ancova"] = (out["re_ancova"] - 1) / (out["re_ancova_oracle"] - 1)
    out["gain_block"] = (out["re_block"] - 1) / (out["re_block_oracle"] - 1)
    out["re_ancova_df"] = out["re_ancova"] * fisher_re_correction(dfs["anc"], dfs["crd"])
    out["re_block_df"] = out["re_block"] * fisher_re_correction(dfs["blk"], dfs["crd"])
    return out
