"""Build figures, tables and the interactive HTML report.

* :func:`demo` — one field, one active-learning run, every kind of figure (seconds).
* :func:`benchmark_report` — publication figures + tables + HTML from saved results.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd

from . import plotting as P
from .active_loop import ActiveLearner
from .baselines import DESIGNS, get_design
from .downstream import _within_block_allocation, rank_blocks
from .field import FieldGrid, make_scenario
from .metrics import field_metrics
from .tables import failure_table, results_table, to_latex, to_markdown

__all__ = ["HIGHLIGHT_METHODS", "METRIC_LABELS", "benchmark_report", "demo"]

METRIC_LABELS = {
    "rmse": "RMSE (lower is better)",
    "mae": "MAE",
    "crps": "CRPS (lower is better)",
    "coverage95": "95% PI coverage (target 0.95)",
    "width95": "95% PI width",
    "hotspot_f1": "Hotspot F1 (higher is better)",
    "r2": "R²",
    "bias": "Bias",
    "re_block": "RE map-guided RCBD vs CRD",
    "re_ancova": "RE ANCOVA vs CRD",
    "gain_block": "Share of oracle blocking gain",
}
HIGHLIGHT_METHODS = ["SRS+OK", "Maximin+OK", "AL-Var+OK", "AL-IMSE+OK", "AL-Hybrid+OK",
                     "AL-QBC+RF(q=5)"]  # fmt: skip


def demo(
    out: str | Path = "demo_output",
    scenario: str = "hotspot",
    budget: int = 30,
    seed: int = 1,
    interactive: bool = True,
) -> dict[str, Any]:
    """Run a small, complete example and write figures (PNG/PDF) and HTML to ``out``."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    grid = FieldGrid(20, 10)
    real = make_scenario(scenario, grid).simulate(np.random.default_rng(seed))
    rng = np.random.default_rng(seed + 1)
    learner = ActiveLearner(
        "ok", "imse", budget=budget, pilot_size=10, record_history=True, random_state=seed
    )
    res = learner.run(real, rng)
    cp = res.checkpoints[budget]
    m = field_metrics(real.Z, cp.mean, cp.sd)
    P.save_figure(
        P.plot_reconstruction(
            real,
            cp.mean,
            cp.sd,
            cp.sampled,
            f"{scenario}: AL-IMSE + ordinary kriging, B = {budget}",
        ),
        out / "reconstruction",
    )
    pretty = {
        "srs": "Random",
        "systematic": "Systematic",
        "stratified": "Stratified",
        "maximin": "Maximin",
        "lhs": "Latin hypercube",
        "maximin_pairs": "Maximin + pairs",
    }
    designs = {
        pretty.get(name, name): get_design(name)(grid, budget, np.random.default_rng(seed))
        for name in DESIGNS
    }
    designs["AL-IMSE"] = cp.sampled
    P.save_figure(
        P.plot_design_gallery(grid, designs, background=real.Z, ncols=len(designs)),
        out / "design_gallery",
    )
    P.save_figure(P.plot_acquisition_steps(grid, res.history), out / "acquisition_steps")
    blocks = rank_blocks(cp.mean, 4)
    trt = _within_block_allocation(blocks, 4, np.random.default_rng(seed).uniform(size=grid.n))
    P.save_figure(
        P.plot_trial_layout(grid, blocks, trt, cp.mean, "4-treatment RCBD, blocks from the map"),
        out / "trial_layout",
    )
    files = sorted(str(p) for p in out.glob("*.png"))
    if interactive:
        from .interactive import animate_active_learning, field_surface, write_report

        tbl = pd.DataFrame([{"metric": k, "value": round(v, 4)} for k, v in m.items()])
        page = write_report(
            out / "demo_report.html",
            "AgriSoilActive demo",
            [
                ("Active learning, step by step", animate_active_learning(real, res)),
                ("The simulated field in 3-D", field_surface(real)),
                ("Accuracy of the final map", tbl),
            ],
            subtitle=f"scenario '{scenario}', 20 × 10 plots, budget B = {budget}, seed {seed}",
        )
        files.append(str(page))
    return {"metrics": m, "files": files, "result": res}


def benchmark_report(
    results: str | Path = "results", out: str | Path = "reports", figures: str | Path | None = None
) -> list[Path]:
    """Create every figure, table and the interactive report from ``results/``."""
    results, out = Path(results), Path(out)
    fig_dir = Path(figures) if figures else out / "figures"
    tab_dir = out / "tables"
    for d in (fig_dir, tab_dir):
        d.mkdir(parents=True, exist_ok=True)
    summ = pd.read_csv(results / "summary.csv")
    raw = pd.read_csv(results / "raw_results.csv.gz")
    budgets = sorted(summ.budget.unique())
    bmax = int(max(budgets))
    hl = [m for m in HIGHLIGHT_METHODS if m in set(summ.method)]
    written: list[Path] = []

    def save(fig: Any, name: str) -> None:
        P.save_figure(fig, fig_dir / name)
        written.append(fig_dir / f"{name}.png")

    save(P.plot_learning_curves(summ, "rmse", hl, METRIC_LABELS["rmse"]), "fig1_learning_rmse")
    save(P.plot_method_dots(summ, "rmse", bmax, METRIC_LABELS["rmse"]), "fig2_methods_rmse")
    save(P.plot_method_dots(summ, "crps", bmax, METRIC_LABELS["crps"]), "fig3_methods_crps")
    save(P.plot_calibration(summ, bmax), "fig4_calibration")
    save(
        P.plot_method_dots(
            summ, "hotspot_f1", bmax, METRIC_LABELS["hotspot_f1"], lower_is_better=False
        ),
        "fig5_hotspot_f1",
    )
    save(P.plot_downstream(summ, bmax), "fig6_downstream_re")
    save(P.plot_runtime(summ, bmax), "fig7_runtime")
    save(
        P.plot_learning_curves(summ, "coverage95", hl, METRIC_LABELS["coverage95"]),
        "fig8_learning_coverage",
    )

    md: list[str] = [
        "# Benchmark tables",
        "",
        "Cells are mean (Monte Carlo SE); bold = best in column.",
        "",
    ]
    specs = [
        ("rmse", True),
        ("crps", True),
        ("coverage95", None),
        ("hotspot_f1", False),
        ("re_block", False),
        ("gain_block", False),
    ]
    for met, low in specs:
        for B in budgets:
            if low is None:  # closeness to 0.95
                t = results_table(summ, met, int(B), mark_best=False)
            else:
                t = results_table(summ, met, int(B), lower_is_better=low)
            md += [f"## {METRIC_LABELS.get(met, met)} — B = {B}", "", to_markdown(t), ""]
            if int(B) == bmax:
                (tab_dir / f"{met}_B{B}.tex").write_text(
                    to_latex(t, f"{METRIC_LABELS.get(met, met)}, B = {B}", f"tab:{met}{B}")
                )
    ft = failure_table(raw)
    md += [
        "## Fit failures and optimiser diagnostics (all scenarios and budgets)",
        "",
        to_markdown(ft),
        "",
    ]
    (tab_dir / "tables.md").write_text("\n".join(md))
    written.append(tab_dir / "tables.md")

    from .interactive import benchmark_explorer, write_report

    plain = results_table(summ, "rmse", bmax, bold=("", ""))
    page = write_report(
        out / "benchmark_report.html",
        "AgriSoilActive benchmark",
        [
            ("Explore every metric", benchmark_explorer(summ, labels=METRIC_LABELS)),
            (f"RMSE at B = {bmax}: mean (MCSE)", plain),
            (
                f"Map-guided blocking efficiency at B = {bmax}",
                results_table(summ, "re_block", bmax, lower_is_better=False, bold=("", "")),
            ),
            ("Fit failures and optimiser diagnostics", ft),
        ],
        subtitle=f"{raw.rep.nunique()} Monte Carlo replicates per scenario · budgets "
        f"{', '.join(map(str, budgets))} · field 20 × 10 plots",
    )
    written.append(page)
    return written
