"""Publication-quality matplotlib figures.

Colour rules (fixed across every figure so readers learn them once):

* **Method family** (categorical, fixed order): static designs = blue,
  active learning with Kriging = orange, active learning with other
  surrogates = aqua. Identity is never colour-only: markers differ too and
  a legend is always present.
* **Maps of fertility** use a single-hue blue ramp (light = low, dark = high);
  **uncertainty** uses a single-hue orange ramp; **signed errors** use a
  blue-gray-red diverging ramp centred on zero.

>>> import matplotlib
>>> matplotlib.use("Agg")
>>> from agrisoilactive.plotting import FAMILY_COLORS
>>> sorted(FAMILY_COLORS)
['Active (Kriging)', 'Active (other)', 'Static design']
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path
from typing import Any, cast

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle

from .field import FieldGrid, FieldRealization, FloatArray, IntArray

__all__ = [
    "CMAP_DIVERGING",
    "CMAP_FIELD",
    "CMAP_SD",
    "FAMILY_COLORS",
    "method_family",
    "plot_acquisition_steps",
    "plot_calibration",
    "plot_design_gallery",
    "plot_downstream",
    "plot_field",
    "plot_learning_curves",
    "plot_method_dots",
    "plot_reconstruction",
    "plot_runtime",
    "plot_trial_layout",
    "publication_style",
    "save_figure",
]

INK, INK2, GRID_INK, AXIS_INK = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
FAMILY_COLORS = {
    "Static design": "#257de0",
    "Active (Kriging)": "#f47230",
    "Active (other)": "#00b894",
}
FAMILY_MARKERS = {"Static design": "o", "Active (Kriging)": "s", "Active (other)": "D"}
LINE_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]

_BLUE = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
_ORANGE = ["#fde6d8", "#fbc7a6", "#f89b68", "#f47230", "#d45a1c", "#a94412", "#7a2f0b"]
CMAP_FIELD = LinearSegmentedColormap.from_list("asa_blue", _BLUE)
CMAP_SD = LinearSegmentedColormap.from_list("asa_orange", _ORANGE)
CMAP_DIVERGING = LinearSegmentedColormap.from_list(
    "asa_div", ["#1757ac", "#6aabf1", "#efefef", "#f08a8a", "#b8292a"]
)


@contextmanager
def publication_style(font_size: float = 9.0) -> Any:
    """Thin marks, recessive grid/axes, vector-friendly fonts."""
    rc: Any = {  # Any: matplotlib types rc keys as a Literal union
        "font.size": font_size,
        "axes.titlesize": font_size + 1,
        "axes.labelsize": font_size,
        "axes.edgecolor": AXIS_INK,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID_INK,
        "grid.linewidth": 0.6,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "legend.frameon": False,
        "lines.linewidth": 2.0,
        "lines.markersize": 5,
        "figure.dpi": 110,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
    with mpl.rc_context(rc):
        yield


def method_family(kind: str, surrogate: str) -> str:
    """Family label used for colour/marker."""
    if kind == "static":
        return "Static design"
    kriging = surrogate.split("_")[0] in ("ok", "uk", "uk2")
    return "Active (Kriging)" if kriging else "Active (other)"


def save_figure(fig: plt.Figure, path: str | Path, formats: Iterable[str] = ("png", "pdf")) -> None:
    """Save ``fig`` as ``path.<fmt>`` for each format and close it."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(p.with_suffix(f".{fmt}"))
    plt.close(fig)


def _top_legend(fig: plt.Figure, ncol: int = 4, title: str | None = None) -> None:
    """One de-duplicated figure legend above the panels (never overlapping axes)."""
    for leg in list(fig.legends):
        leg.remove()
    uniq: dict[str, Any] = {}
    for ax in fig.axes:
        for h, lab in zip(*ax.get_legend_handles_labels(), strict=True):
            if not lab.startswith("_"):
                uniq.setdefault(lab, h)
    rows = int(np.ceil(len(uniq) / max(ncol, 1)))
    height = float(getattr(fig, "_asa_base_height", fig.get_figheight()))
    fig._asa_base_height = height  # type: ignore[attr-defined]
    fig.set_figheight(height + 0.3 * rows + (0.3 if title else 0.0))
    top = 1.0 - (0.3 * rows + (0.3 if title else 0.0)) / fig.get_figheight()
    fig.tight_layout(rect=(0, 0, 1, top))
    fig.legend(
        uniq.values(),
        uniq.keys(),
        loc="lower center",
        ncol=ncol,
        bbox_to_anchor=(0.5, top),
        frameon=False,
    )
    if title:
        fig.suptitle(title, x=0.01, y=0.995, ha="left", va="top", color=INK2)


# ---------------------------------------------------------------------------
# Maps
# ---------------------------------------------------------------------------
def plot_field(
    grid: FieldGrid,
    values: FloatArray,
    ax: plt.Axes | None = None,
    title: str = "",
    cmap: Any = CMAP_FIELD,
    points: IntArray | None = None,
    new_points: IntArray | None = None,
    cbar_label: str = "",
    norm: Any = None,
    vmin: float | None = None,
    vmax: float | None = None,
) -> plt.Axes:
    """Plot-level map with optional sampled (dots) and newly selected (rings) plots."""
    if ax is None:
        _, ax = plt.subplots(figsize=(3, 5))
    M = grid.to_matrix(values)
    ex, ey = grid.n_cols * grid.dx, grid.n_rows * grid.dy
    im = ax.imshow(
        M,
        origin="lower",
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
        extent=(-grid.dx / 2, ex - grid.dx / 2, -grid.dy / 2, ey - grid.dy / 2),
        interpolation="nearest",
        aspect="equal",
    )
    S = grid.coords
    if points is not None and len(points):
        ax.scatter(
            S[points, 0],
            S[points, 1],
            s=22,
            c=INK,
            edgecolors="white",
            linewidths=1.0,
            zorder=3,
            label="sampled",
        )
    if new_points is not None and len(new_points):
        ax.scatter(
            S[new_points, 0],
            S[new_points, 1],
            s=70,
            facecolors="none",
            edgecolors="#ec4647",
            linewidths=1.8,
            zorder=4,
            label="next",
        )
    ax.set_title(title)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = plt.colorbar(im, ax=ax, fraction=0.06, pad=0.03)
    cast(Any, cb.outline).set_visible(False)
    cb.ax.tick_params(labelsize=7, colors=INK2)
    if cbar_label:
        cb.set_label(cbar_label, color=INK2)
    return ax


def plot_reconstruction(
    real: FieldRealization,
    mean: FloatArray,
    sd: FloatArray,
    sampled: IntArray,
    title: str = "",
    units: str = "mg/kg",
) -> plt.Figure:
    """Four panels: truth, prediction, predictive SD, signed error."""
    g = real.grid
    with publication_style():
        fig, axes = plt.subplots(1, 4, figsize=(10, 4.4))
        lo, hi = float(min(real.Z.min(), mean.min())), float(max(real.Z.max(), mean.max()))
        plot_field(g, real.Z, axes[0], "True fertility Z", vmin=lo, vmax=hi, cbar_label=units)
        plot_field(
            g, mean, axes[1], "Reconstruction", points=sampled, vmin=lo, vmax=hi, cbar_label=units
        )
        plot_field(g, sd, axes[2], "Predictive SD", cmap=CMAP_SD, points=sampled, cbar_label=units)
        err = mean - real.Z
        lim = float(np.max(np.abs(err))) or 1.0
        plot_field(
            g,
            err,
            axes[3],
            "Error (pred - true)",
            cmap=CMAP_DIVERGING,
            norm=TwoSlopeNorm(0.0, -lim, lim),
            cbar_label=units,
        )
        if title:
            fig.suptitle(title, color=INK, x=0.02, ha="left")
        fig.tight_layout()
    return fig


def plot_design_gallery(
    grid: FieldGrid,
    designs: Mapping[str, IntArray],
    background: FloatArray | None = None,
    ncols: int = 5,
) -> plt.Figure:
    """Small multiples of sampling layouts (optionally over a faint fertility map)."""
    n = len(designs)
    nrow = int(np.ceil(n / ncols))
    with publication_style():
        fig, axes = plt.subplots(nrow, ncols, figsize=(2.1 * ncols, 3.6 * nrow), squeeze=False)
        S = grid.coords
        for ax, (name, idx) in zip(axes.ravel(), designs.items(), strict=False):
            if background is not None:
                ax.imshow(
                    grid.to_matrix(background),
                    origin="lower",
                    cmap=CMAP_FIELD,
                    alpha=0.55,
                    extent=(-0.5, grid.n_cols - 0.5, -0.5, grid.n_rows - 0.5),
                )
            else:
                for r in range(grid.n_rows):
                    for c in range(grid.n_cols):
                        ax.add_patch(
                            Rectangle((c - 0.5, r - 0.5), 1, 1, fill=False, ec=GRID_INK, lw=0.5)
                        )
            ax.scatter(S[idx, 0], S[idx, 1], s=26, c=INK, edgecolors="white", lw=1.0, zorder=3)
            ax.set_xlim(-0.5, grid.n_cols - 0.5)
            ax.set_ylim(-0.5, grid.n_rows - 0.5)
            ax.set_aspect("equal")
            ax.set_title(f"{name}\n(n = {len(idx)})")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.grid(False)
            for sp in ax.spines.values():
                sp.set_visible(False)
        for ax in axes.ravel()[n:]:
            ax.set_visible(False)
        fig.tight_layout()
    return fig


def plot_acquisition_steps(
    grid: FieldGrid,
    history: Sequence[dict[str, Any]],
    steps: Sequence[int] | None = None,
    what: str = "scores",
) -> plt.Figure:
    """How the acquisition surface evolves: one panel per selected step."""
    steps = (
        list(steps)
        if steps is not None
        else list(np.unique(np.linspace(0, len(history) - 1, min(4, len(history))).astype(int)))
    )
    with publication_style():
        fig, axes = plt.subplots(1, len(steps), figsize=(2.6 * len(steps), 4.4), squeeze=False)
        for ax, s in zip(axes[0], steps, strict=True):
            h = history[s]
            v = np.where(np.isnan(h[what]), np.nanmin(h[what]), h[what])
            plot_field(
                grid,
                v,
                ax,
                f"step {h['step']} (n = {h['n']})",
                cmap=CMAP_SD if what != "mean" else CMAP_FIELD,
                points=h["sampled"],
                new_points=np.asarray(h["selected"]),
            )
        fig.tight_layout()
    return fig


def plot_trial_layout(
    grid: FieldGrid,
    blocks: IntArray,
    treatments: IntArray,
    fertility: FloatArray | None = None,
    title: str = "Map-guided block layout",
) -> plt.Figure:
    """Field-trial layout: block outlines, treatment letters, optional fertility backdrop."""
    letters = "ABCDEFGHIJKLMNOP"
    with publication_style():
        fig, ax = plt.subplots(figsize=(4.2, 7.0))
        if fertility is not None:
            ax.imshow(
                grid.to_matrix(fertility),
                origin="lower",
                cmap=CMAP_FIELD,
                alpha=0.8,
                extent=(-0.5, grid.n_cols - 0.5, -0.5, grid.n_rows - 0.5),
            )
        B = np.asarray(blocks).reshape(grid.n_rows, grid.n_cols)
        rows, cols = grid.rows, grid.cols
        for u in range(grid.n):
            r, c = rows[u], cols[u]
            ax.text(
                c,
                r,
                letters[int(treatments[u])],
                ha="center",
                va="center",
                fontsize=7,
                color=INK,
                fontweight="bold",
            )
            # draw an edge wherever the neighbour belongs to a different block
            for dr, dc, seg in (
                (0, 1, ((c + 0.5, c + 0.5), (r - 0.5, r + 0.5))),
                (1, 0, ((c - 0.5, c + 0.5), (r + 0.5, r + 0.5))),
                (0, -1, ((c - 0.5, c - 0.5), (r - 0.5, r + 0.5))),
                (-1, 0, ((c - 0.5, c + 0.5), (r - 0.5, r - 0.5))),
            ):
                rr, cc = r + dr, c + dc
                inside = 0 <= rr < grid.n_rows and 0 <= cc < grid.n_cols
                if not inside or B[rr, cc] != B[r, c]:
                    ax.plot(*seg, color=INK, lw=1.2 if inside else 2.0, solid_capstyle="round")
        ax.set_xlim(-0.6, grid.n_cols - 0.4)
        ax.set_ylim(-0.6, grid.n_rows - 0.4)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_title(title)
        fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Benchmark summaries (input: output of metrics.summarize)
# ---------------------------------------------------------------------------
def _families(summary: pd.DataFrame) -> pd.Series:
    return pd.Series(
        [method_family(k, s) for k, s in zip(summary["kind"], summary["surrogate"], strict=True)],
        index=summary.index,
    )


def plot_learning_curves(
    summary: pd.DataFrame,
    metric: str = "rmse",
    methods: Sequence[str] | None = None,
    ylabel: str | None = None,
    scenarios: Sequence[str] | None = None,
) -> plt.Figure:
    """Metric vs budget B (mean ± 2 MCSE), one panel per scenario, direct end labels."""
    scenarios = list(scenarios or summary["scenario"].unique())
    methods = list(methods or summary["method"].unique())
    colors = {m: LINE_COLORS[i % len(LINE_COLORS)] for i, m in enumerate(methods)}
    markers = ["o", "s", "D", "^", "v", "P", "X"]
    with publication_style():
        fig, axes = plt.subplots(
            1, len(scenarios), figsize=(3.6 * len(scenarios), 3.4), squeeze=False, sharey=False
        )
        for ax, sc in zip(axes[0], scenarios, strict=True):
            d = summary[summary.scenario == sc]
            for i, m in enumerate(methods):
                dm = d[d.method == m].sort_values("budget")
                if dm.empty:
                    continue
                ax.errorbar(
                    dm.budget,
                    dm[f"{metric}_mean"],
                    yerr=2 * dm[f"{metric}_mcse"],
                    color=colors[m],
                    marker=markers[i % len(markers)],
                    ms=5,
                    lw=2,
                    capsize=2,
                    label=m,
                )
            ax.set_title(sc.replace("_", " "))
            ax.set_xlabel("budget B (samples)")
            ax.set_xticks(sorted(d.budget.unique()))
        axes[0][0].set_ylabel(ylabel or metric)
        _top_legend(fig, ncol=min(len(methods), 4))
    return fig


def plot_method_dots(
    summary: pd.DataFrame,
    metric: str = "rmse",
    budget: int | None = None,
    xlabel: str | None = None,
    reference: float | None = None,
    lower_is_better: bool = True,
) -> plt.Figure:
    """Dot plot of every method (mean ± 2 MCSE) per scenario, coloured by family."""
    budget = budget if budget is not None else int(summary.budget.max())
    d = summary[summary.budget == budget].copy()
    d["family"] = _families(d)
    scenarios = list(d.scenario.unique())
    order = (
        d.groupby("method")[f"{metric}_mean"]
        .mean()
        .sort_values(ascending=not lower_is_better)
        .index.tolist()
    )[::-1]
    with publication_style():
        fig, axes = plt.subplots(
            1,
            len(scenarios),
            figsize=(3.3 * len(scenarios), 0.26 * len(order) + 1.3),
            squeeze=False,
            sharey=True,
        )
        ypos = {m: i for i, m in enumerate(order)}
        for ax, sc in zip(axes[0], scenarios, strict=True):
            ds = d[d.scenario == sc]
            for fam, g in ds.groupby("family"):
                y = g.method.map(ypos)
                ax.errorbar(
                    g[f"{metric}_mean"],
                    y,
                    xerr=2 * g[f"{metric}_mcse"],
                    fmt="none",
                    ecolor=FAMILY_COLORS[str(fam)],
                    elinewidth=1.5,
                    capsize=0,
                )
                ax.scatter(
                    g[f"{metric}_mean"],
                    y,
                    s=34,
                    color=FAMILY_COLORS[str(fam)],
                    marker=FAMILY_MARKERS[str(fam)],
                    edgecolors="white",
                    lw=1.0,
                    zorder=3,
                    label=fam,
                )
            if reference is not None:
                ax.axvline(reference, color=INK2, lw=1, ls="--")
            ax.set_title(sc.replace("_", " "))
            ax.set_xlabel(xlabel or metric)
            ax.set_yticks(range(len(order)))
            ax.set_yticklabels(order)
            ax.grid(axis="y", visible=False)
        _top_legend(fig, ncol=3, title=f"B = {budget}")
    return fig


def plot_calibration(summary: pd.DataFrame, budget: int | None = None) -> plt.Figure:
    """Coverage of the nominal 95% interval vs mean interval width."""
    budget = budget if budget is not None else int(summary.budget.max())
    d = summary[summary.budget == budget].copy()
    d["family"] = _families(d)
    scenarios = list(d.scenario.unique())
    with publication_style():
        fig, axes = plt.subplots(
            1, len(scenarios), figsize=(3.5 * len(scenarios), 3.4), squeeze=False
        )
        for ax, sc in zip(axes[0], scenarios, strict=True):
            ds = d[d.scenario == sc]
            ax.axhline(0.95, color=INK2, lw=1, ls="--", label="nominal 0.95")
            for fam, g in ds.groupby("family"):
                ax.errorbar(
                    g.width95_mean,
                    g.coverage95_mean,
                    yerr=2 * g.coverage95_mcse,
                    fmt="none",
                    ecolor=FAMILY_COLORS[str(fam)],
                    elinewidth=1.2,
                )
                ax.scatter(
                    g.width95_mean,
                    g.coverage95_mean,
                    s=36,
                    marker=FAMILY_MARKERS[str(fam)],
                    color=FAMILY_COLORS[str(fam)],
                    edgecolors="white",
                    lw=1.0,
                    zorder=3,
                    label=fam,
                )
            worst = ds.loc[(ds.coverage95_mean - 0.95).abs().nlargest(2).index]
            for _, r in worst.iterrows():
                ax.annotate(
                    r.method,
                    (r.width95_mean, r.coverage95_mean),
                    fontsize=6.5,
                    color=INK,
                    xytext=(4, -8),
                    textcoords="offset points",
                )
            ax.set_title(sc.replace("_", " "))
            ax.set_xlabel("mean 95% interval width")
        axes[0][0].set_ylabel("empirical coverage")
        _top_legend(fig, ncol=4, title=f"B = {budget}")
    return fig


def plot_downstream(summary: pd.DataFrame, budget: int | None = None) -> plt.Figure:
    """Relative efficiency of map-guided blocking vs CRD, with oracle and geometric references."""
    budget = budget if budget is not None else int(summary.budget.max())
    fig = plot_method_dots(
        summary, "re_block", budget, xlabel="RE of map-guided RCBD vs CRD", lower_is_better=False
    )
    d = summary[summary.budget == budget]
    for ax, sc in zip(fig.axes, d.scenario.unique(), strict=False):
        ds = d[d.scenario == sc]
        o = float(ds.re_block_oracle_mean.mean())
        g = float(ds.re_geo_mean.mean())
        ax.axvline(o, color=INK, lw=1, ls="--", label="oracle: blocks from true map")
        ax.axvline(g, color=INK2, lw=1, ls=":", label="geometric blocks (no map)")
    _top_legend(fig, ncol=5, title=f"B = {budget}")
    return fig


def plot_runtime(summary: pd.DataFrame, budget: int | None = None) -> plt.Figure:
    """Wall-clock seconds per replicate (log scale)."""
    budget = budget if budget is not None else int(summary.budget.max())
    sub = summary[summary.budget == budget]
    d = pd.DataFrame(
        sub.groupby(["method", "kind", "surrogate"], as_index=False)["runtime_total_mean"].mean()
    )
    d["family"] = _families(d)
    d = d.sort_values("runtime_total_mean")
    with publication_style():
        fig, ax = plt.subplots(figsize=(5.2, 0.26 * len(d) + 1.2))
        for i, (_, r) in enumerate(d.iterrows()):
            ax.hlines(i, 0, r.runtime_total_mean, color=FAMILY_COLORS[r.family], lw=2)
            ax.scatter(
                r.runtime_total_mean,
                i,
                color=FAMILY_COLORS[r.family],
                s=30,
                marker=FAMILY_MARKERS[r.family],
                zorder=3,
                edgecolors="white",
                lw=1,
            )
            ax.text(
                r.runtime_total_mean * 1.15,
                i,
                f"{r.runtime_total_mean:.2f}s",
                va="center",
                fontsize=7,
                color=INK2,
            )
        ax.set_yticks(range(len(d)))
        ax.set_yticklabels(d.method)
        ax.set_xscale("log")
        ax.set_xlabel(f"seconds per replicate (B = {budget})")
        ax.grid(axis="y", visible=False)
        fig.tight_layout()
    return fig
