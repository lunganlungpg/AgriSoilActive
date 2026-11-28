"""Interactive Plotly figures and a self-contained HTML report.

Requires the optional dependency ``plotly`` (``pip install agrisoilactive[interactive]``).

* :func:`animate_active_learning` — slider/play through every acquisition step:
  prediction, uncertainty and acquisition surface with sampled plots.
* :func:`benchmark_explorer` — pick a metric from a dropdown; lines are methods,
  panels are scenarios, error bars are ±2 MCSE; hover shows exact values.
* :func:`field_surface` — rotatable 3-D view of a simulated fertility field.
* :func:`write_report` — combine figures, tables and text into one HTML page.
"""

from __future__ import annotations

import html
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .active_loop import ActiveResult
from .field import FieldRealization

__all__ = ["animate_active_learning", "benchmark_explorer", "field_surface", "write_report"]

BLUE_SCALE = [[0, "#cce3fd"], [0.33, "#6aabf1"], [0.66, "#2370cd"], [1, "#0e3d7e"]]
ORANGE_SCALE = [[0, "#fde6d8"], [0.4, "#f89b68"], [0.75, "#d45a1c"], [1, "#7a2f0b"]]
LINE_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2",
               "#ec4647"]  # fmt: skip
FONT = dict(family="Inter, system-ui, -apple-system, Segoe UI, sans-serif", size=12,
            color="#191919")  # fmt: skip


def _go() -> Any:
    try:
        import plotly.graph_objects as go
    except ImportError as exc:  # pragma: no cover
        raise ImportError("install plotly: pip install 'agrisoilactive[interactive]'") from exc
    return go


def _layout(fig: Any, title: str, height: int) -> Any:
    fig.update_layout(
        title=dict(text=title, x=0.01, font=dict(size=15)),
        height=height,
        font=FONT,
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="#ffffff",
        margin=dict(l=50, r=20, t=70, b=50),
        hoverlabel=dict(bgcolor="white", font_size=12),
    )
    return fig


def animate_active_learning(
    real: FieldRealization, result: ActiveResult, title: str = "Active learning, step by step"
) -> Any:
    """Animated three-panel view of ``result.history`` (run with ``record_history=True``)."""
    go = _go()
    from plotly.subplots import make_subplots

    if not result.history:
        raise ValueError("run ActiveLearner(..., record_history=True) to record history")
    g = real.grid
    S = g.coords
    x = np.arange(g.n_cols) * g.dx
    y = np.arange(g.n_rows) * g.dy
    zlo = float(min(real.Z.min(), min(np.nanmin(h["mean"]) for h in result.history)))
    zhi = float(max(real.Z.max(), max(np.nanmax(h["mean"]) for h in result.history)))
    sdhi = float(max(np.nanmax(h["sd"]) for h in result.history))

    def traces(h: dict[str, Any]) -> list[Any]:
        sc = np.where(np.isnan(h["scores"]), np.nan, h["scores"])
        samp, new = np.asarray(h["sampled"]), np.asarray(h["selected"])
        pts = [
            go.Scatter(
                x=S[samp, 0],
                y=S[samp, 1],
                mode="markers",
                showlegend=False,
                marker=dict(size=8, color="#191919", line=dict(color="white", width=1.5)),
                hovertemplate="sampled plot<br>x=%{x}, y=%{y}<extra></extra>",
            )
            for _ in range(3)
        ]
        nxt = [
            go.Scatter(
                x=S[new, 0],
                y=S[new, 1],
                mode="markers",
                showlegend=False,
                marker=dict(size=15, color="rgba(0,0,0,0)", line=dict(color="#ec4647", width=2.5)),
                hovertemplate="next sample<extra></extra>",
            )
            for _ in range(3)
        ]
        return [
            go.Heatmap(
                z=g.to_matrix(h["mean"]),
                x=x,
                y=y,
                colorscale=BLUE_SCALE,
                zmin=zlo,
                zmax=zhi,
                colorbar=dict(x=0.29, len=0.85, thickness=10),
                hovertemplate="x=%{x}, y=%{y}<br>prediction %{z:.2f}<extra></extra>",
            ),
            go.Heatmap(
                z=g.to_matrix(h["sd"]),
                x=x,
                y=y,
                colorscale=ORANGE_SCALE,
                zmin=0,
                zmax=sdhi,
                colorbar=dict(x=0.645, len=0.85, thickness=10),
                hovertemplate="x=%{x}, y=%{y}<br>SD %{z:.2f}<extra></extra>",
            ),
            go.Heatmap(
                z=g.to_matrix(sc),
                x=x,
                y=y,
                colorscale=ORANGE_SCALE,
                colorbar=dict(x=1.0, len=0.85, thickness=10),
                hovertemplate="x=%{x}, y=%{y}<br>acquisition %{z:.3g}<extra></extra>",
            ),
            *pts,
            *nxt,
        ]

    fig = make_subplots(
        rows=1,
        cols=3,
        horizontal_spacing=0.08,
        subplot_titles=("Prediction", "Uncertainty (SD)", "Acquisition score"),
    )
    axes = [(1, 1), (1, 2), (1, 3)]
    first = traces(result.history[0])
    for i, tr in enumerate(first):  # heatmaps, sampled dots, next-sample rings: cycle panels
        r, c = axes[i % 3]
        fig.add_trace(tr, row=r, col=c)
    frames = [
        go.Frame(
            data=traces(h),
            name=str(h["step"]),
            layout=dict(title_text=f"{title} — n = {h['n']} samples"),
        )
        for h in result.history
    ]
    fig.frames = frames
    steps = [
        dict(
            method="animate",
            label=str(h["n"]),
            args=[
                [str(h["step"])],
                dict(
                    mode="immediate",
                    frame=dict(duration=0, redraw=True),
                    transition=dict(duration=0),
                ),
            ],
        )
        for h in result.history
    ]
    fig.update_layout(
        sliders=[
            dict(
                active=0,
                steps=steps,
                x=0.08,
                len=0.9,
                y=-0.02,
                currentvalue=dict(prefix="samples so far: "),
            )
        ],
        updatemenus=[
            dict(
                type="buttons",
                x=0.0,
                y=-0.08,
                showactive=False,
                buttons=[
                    dict(
                        label="▶ play",
                        method="animate",
                        args=[None, dict(frame=dict(duration=600, redraw=True), fromcurrent=True)],
                    ),
                    dict(
                        label="❚❚ pause",
                        method="animate",
                        args=[[None], dict(mode="immediate", frame=dict(duration=0, redraw=False))],
                    ),
                ],
            )
        ],
    )
    for c in (1, 2, 3):
        fig.update_xaxes(showgrid=False, zeroline=False, title_text="x (m)", row=1, col=c)
        fig.update_yaxes(
            showgrid=False, zeroline=False, scaleanchor=f"x{'' if c == 1 else c}", row=1, col=c
        )
    return _layout(fig, f"{title} — n = {result.history[0]['n']} samples", 620)


def benchmark_explorer(
    summary: pd.DataFrame,
    metrics: Sequence[str] | None = None,
    methods: Sequence[str] | None = None,
    labels: dict[str, str] | None = None,
) -> Any:
    """Dropdown-driven learning curves (mean ± 2 MCSE) for every metric and method."""
    go = _go()
    from plotly.subplots import make_subplots

    metrics = list(metrics or ["rmse", "crps", "coverage95", "hotspot_f1", "re_block", "re_ancova"])
    labels = labels or {}
    methods = list(methods or summary.method.unique())
    scen = list(summary.scenario.unique())
    fig = make_subplots(
        rows=1,
        cols=len(scen),
        subplot_titles=[s.replace("_", " ") for s in scen],
        horizontal_spacing=0.06,
    )
    n_per_metric = len(methods) * len(scen)
    for mi, met in enumerate(metrics):
        for k, m in enumerate(methods):
            for j, sc in enumerate(scen):
                d = summary[(summary.method == m) & (summary.scenario == sc)].sort_values("budget")
                fig.add_trace(
                    go.Scatter(
                        x=d.budget,
                        y=d[f"{met}_mean"],
                        name=m,
                        legendgroup=m,
                        showlegend=(j == 0),
                        visible=(mi == 0),
                        mode="lines+markers",
                        line=dict(color=LINE_COLORS[k % 8], width=2),
                        marker=dict(
                            size=7,
                            symbol=["circle", "square", "diamond", "triangle-up"][k // 8 % 4],
                        ),
                        error_y=dict(type="data", array=2 * d[f"{met}_mcse"], thickness=1, width=3),
                        customdata=np.column_stack([d[f"{met}_mcse"], d[f"{met}_n"]]),
                        hovertemplate=(
                            f"<b>{m}</b><br>B=%{{x}}<br>{labels.get(met, met)} = %{{y:.4f}}"
                            "<br>MCSE %{customdata[0]:.4f} (M=%{customdata[1]})<extra></extra>"
                        ),
                    ),
                    row=1,
                    col=j + 1,
                )
    buttons = []
    for mi, met in enumerate(metrics):
        vis = [False] * (len(metrics) * n_per_metric)
        vis[mi * n_per_metric : (mi + 1) * n_per_metric] = [True] * n_per_metric
        buttons.append(
            dict(
                label=labels.get(met, met),
                method="update",
                args=[{"visible": vis}, {"yaxis.title.text": labels.get(met, met)}],
            )
        )
    fig.update_layout(
        updatemenus=[dict(buttons=buttons, x=0.0, y=1.17, xanchor="left", showactive=True)],
        legend=dict(orientation="h", y=-0.22),
    )
    fig.update_xaxes(title_text="budget B", gridcolor="#e7e7e7")
    fig.update_yaxes(gridcolor="#e7e7e7")
    fig.update_yaxes(title_text=labels.get(metrics[0], metrics[0]), row=1, col=1)
    return _layout(fig, "Benchmark explorer — choose a metric", 620)


def field_surface(real: FieldRealization, title: str = "Simulated soil fertility (3-D)") -> Any:
    """Rotatable 3-D surface of the latent field ``Z``."""
    go = _go()
    g = real.grid
    fig = go.Figure(
        go.Surface(
            z=g.to_matrix(real.Z),
            x=np.arange(g.n_cols) * g.dx,
            y=np.arange(g.n_rows) * g.dy,
            colorscale=BLUE_SCALE,
            hovertemplate="x=%{x}, y=%{y}<br>Z=%{z:.2f}<extra></extra>",
        )
    )
    fig.update_layout(
        scene=dict(
            xaxis_title="x (m)",
            yaxis_title="y (m)",
            zaxis_title="Z",
            aspectratio=dict(x=0.6, y=1.2, z=0.5),
        )
    )
    return _layout(fig, title, 560)


_CSS = """
:root { --surface:#ffffff; --page:#f9f9f9; --ink:#191919; --ink2:#666666; --rule:#e7e7e7;
        --accent:#257de0; }
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) {
  --surface:#191919; --page:#0b0b0b; --ink:#efefef; --ink2:#9c9c9c; --rule:#303030;
  --accent:#338ced; } }
:root[data-theme="dark"] { --surface:#191919; --page:#0b0b0b; --ink:#efefef; --ink2:#9c9c9c;
  --rule:#303030; --accent:#338ced; }
body { background:var(--page); color:var(--ink); margin:0;
       font:15px/1.55 Inter, system-ui, -apple-system, "Segoe UI", sans-serif; }
main { max-width:1180px; margin:0 auto; padding:24px 16px 64px; }
h1 { font-size:28px; margin:8px 0 4px; } h2 { font-size:20px; margin:36px 0 8px; }
.sub { color:var(--ink2); margin:0 0 20px; }
.card { background:var(--surface); border:1px solid var(--rule); border-radius:10px;
        padding:12px; margin:12px 0; overflow-x:auto; }
table { border-collapse:collapse; font-size:13px; width:100%; }
th, td { padding:6px 10px; border-bottom:1px solid var(--rule); text-align:right;
         white-space:nowrap; }
th:first-child, td:first-child { text-align:left; }
th { color:var(--ink2); font-weight:600; }
p, li { max-width:75ch; } code { font-size:13px; }
nav a { color:var(--accent); margin-right:14px; text-decoration:none; }
"""


def write_report(
    path: str | Path,
    title: str,
    sections: Sequence[tuple[str, Any]],
    subtitle: str = "",
    offline: bool = False,
) -> Path:
    """Write a single HTML page.

    ``sections`` is a list of ``(heading, content)`` where content is a Plotly
    figure, a :class:`pandas.DataFrame` (rendered as a table) or an HTML string.
    Plotly.js is loaded once from its CDN, or embedded (~4 MB) when ``offline=True``.
    """
    body: list[str] = []
    nav: list[str] = []
    first_fig = True
    for i, (head, content) in enumerate(sections):
        anchor = f"s{i}"
        nav.append(f'<a href="#{anchor}">{html.escape(head)}</a>')
        body.append(f'<h2 id="{anchor}">{html.escape(head)}</h2>')
        if hasattr(content, "to_html") and hasattr(content, "layout"):
            div = content.to_html(
                full_html=False,
                include_plotlyjs=(True if offline else "cdn") if first_fig else False,
                config={"displaylogo": False, "responsive": True},
                auto_play=False,
            )
            first_fig = False
            body.append(f'<div class="card">{div}</div>')
        elif isinstance(content, pd.DataFrame):
            body.append(f'<div class="card">{content.to_html(index=False, border=0)}</div>')
        else:
            body.append(str(content))
    page = (
        f'<!doctype html><html lang="en"><head><meta charset="utf-8">'
        f'<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{html.escape(title)}</title><style>{_CSS}</style></head><body><main>"
        f'<h1>{html.escape(title)}</h1><p class="sub">{html.escape(subtitle)}</p>'
        f"<nav>{''.join(nav)}</nav>{''.join(body)}</main></body></html>"
    )
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(page, encoding="utf-8")
    return p
