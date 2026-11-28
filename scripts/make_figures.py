#!/usr/bin/env python
"""Build every figure, table and HTML report from saved benchmark results.

    python scripts/make_figures.py --results results --out reports

Also writes two post-hoc analyses used in the manuscript:

* ``reports/tables/paired_vs_reference.csv`` — CRN-paired differences of every
  method against ``Maximin+OK`` (RMSE, CRPS, hotspot F1), with MCSE;
* ``reports/tables/coverage_by_boundary.csv`` — kriging coverage split by
  whether the final REML optimum lay on a parameter bound.
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from agrisoilactive.metrics import mcse_mean, paired_comparison
from agrisoilactive.report import benchmark_report, demo
from agrisoilactive.tables import to_markdown

REFERENCE = "Maximin+OK"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=Path("results"))
    p.add_argument("--out", type=Path, default=Path("reports"))
    args = p.parse_args(argv)

    written = benchmark_report(args.results, args.out)

    # Demo figures used in the README (one hotspot field, AL-IMSE + OK, B = 30).
    tmp = args.out / "_demo"
    demo(tmp, scenario="hotspot", budget=30, seed=1)
    for f in tmp.iterdir():
        if f.suffix in (".png", ".pdf"):
            shutil.move(str(f), args.out / "figures" / f"demo_{f.name}")
        elif f.suffix == ".html":
            shutil.move(str(f), args.out / f.name)
    shutil.rmtree(tmp)
    # Follow-up experiment (close pairs), if it has been run.
    fu = args.results / "followup_pairs" / "summary.csv"
    if fu.exists():
        from agrisoilactive import plotting as P

        fs = pd.read_csv(fu)
        order = ["Maximin+OK", "MaximinPairs10+OK", "MaximinPairs20+OK",
                 "MaximinPairs30+OK", "SRS+OK"]  # fmt: skip
        for met, name, lab in (
            ("coverage95", "fig9_pairs_coverage", "95% PI coverage (target 0.95)"),
            ("rmse", "fig10_pairs_rmse", "RMSE (lower is better)"),
        ):
            fig = P.plot_learning_curves(fs, met, order, lab)
            P.save_figure(fig, args.out / "figures" / name)
            written.append(args.out / "figures" / f"{name}.png")

    # Follow-ups from scripts/run_followup.py (anisotropy, larger field).
    from agrisoilactive import plotting as P

    for study, name, methods in (
        ("aniso", "fig11_aniso_rmse",
         ["Maximin+OK", "Maximin+OK-aniso", "AL-IMSE+OK", "AL-IMSE+OK-aniso"]),
        ("large", "fig12_large_field_rmse",
         ["SRS+OK", "Systematic+OK", "Maximin+OK", "AL-IMSE+OK(q=5)", "AL-MI+OK(q=5)"]),
    ):  # fmt: skip
        f = args.results / f"followup_{study}" / "summary.csv"
        if f.exists():
            fig = P.plot_learning_curves(pd.read_csv(f), "rmse", methods, "RMSE (lower is better)")
            P.save_figure(fig, args.out / "figures" / name)
            written.append(args.out / "figures" / f"{name}.png")

    raw = pd.read_csv(args.results / "raw_results.csv.gz")
    tab = args.out / "tables"

    frames = []
    for metric in ("rmse", "crps", "hotspot_f1", "re_block"):
        pc = paired_comparison(raw, metric, REFERENCE)
        pc = pc.rename(columns={f"diff_{metric}": "diff"})
        pc.insert(2, "metric", metric)
        frames.append(pc)
    paired = pd.concat(frames, ignore_index=True)
    paired.to_csv(tab / "paired_vs_reference.csv", index=False)

    krig = raw[raw.surrogate.isin(["ok", "uk"])].copy()
    rows = []
    for (sc, ab), g in krig.groupby(["scenario", "at_bound"]):
        v = g.coverage95.to_numpy(float)
        rows.append(
            {
                "scenario": sc,
                "at_bound": bool(ab),
                "n": len(v),
                "coverage95": float(np.nanmean(v)),
                "mcse": mcse_mean(v),
            }
        )
    cov_b = pd.DataFrame(rows)
    cov_b.to_csv(tab / "coverage_by_boundary.csv", index=False)
    share = (
        krig.groupby("method")
        .at_bound.mean()
        .round(3)
        .sort_values()
        .reset_index()
        .rename(columns={"at_bound": "share_at_bound"})
    )

    bmax = int(raw.budget.max())
    key = paired[(paired.budget == bmax) & (paired.metric == "rmse")]
    key = key[["scenario", "method", "diff", "diff_mcse", "ratio", "p_better"]].round(4)
    md = [
        "",
        f"## CRN-paired RMSE difference vs {REFERENCE} (B = {bmax}; negative = better)",
        "",
        to_markdown(key),
        "",
        "## Kriging 95% coverage by REML boundary status (all budgets)",
        "",
        to_markdown(cov_b.round(4)),
        "",
        "## Share of kriging fits with an optimum on a parameter bound",
        "",
        to_markdown(share),
        "",
    ]
    with (tab / "tables.md").open("a") as fh:
        fh.write("\n".join(md))

    info = json.loads((args.results / "run_info.json").read_text())
    findings = {
        "n_reps": info["n_reps"],
        "wall_seconds": info["wall_seconds"],
        "total_rows": len(raw),
        "final_fit_failures": int(raw.fit_failed.sum()),
        "nonconverged_final_fits": int((~raw.converged.astype(bool)).sum()),
        "nonconverged_step_fits": int(raw.n_nonconverged.fillna(0).sum()),
        "fallback_steps": int(raw.n_fallback_steps.fillna(0).sum()),
    }
    (args.out / "key_findings.json").write_text(json.dumps(findings, indent=2))
    for f in [*written, tab / "paired_vs_reference.csv", tab / "coverage_by_boundary.csv"]:
        print(f)
    print(json.dumps(findings, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
