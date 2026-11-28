#!/usr/bin/env python
"""Follow-up experiment: do close sample pairs fix kriging calibration?

The main study found that ordinary-kriging 95% intervals under-cover on
space-filling designs, and that REML often puts the nugget on its lower bound
for those designs. Hypothesis: spending part of the budget on close pairs makes
the nugget estimable, restoring coverage at little cost in RMSE.

Design: same seed, scenarios, budgets and M as the main study, so ``SRS+OK``
and ``Maximin+OK`` reproduce the main-study rows exactly (checked below).

    python scripts/run_followup_pairs.py --reps 200 --n-jobs 4
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import pandas as pd

from agrisoilactive.benchmark import BenchmarkConfig, MethodSpec, run_benchmark
from agrisoilactive.metrics import paired_comparison, summarize
from agrisoilactive.tables import to_markdown

METHODS = [
    MethodSpec("SRS+OK", "static", "srs", "ok"),
    MethodSpec("Maximin+OK", "static", "maximin", "ok"),
    *[
        MethodSpec(f"MaximinPairs{int(f * 100)}+OK", "static", "maximin_pairs", "ok",
                   design_kwargs=(("pair_fraction", f),))
        for f in (0.1, 0.2, 0.3)
    ],
]  # fmt: skip
METRICS = ["rmse", "crps", "coverage95", "width95", "hotspot_f1", "re_block", "at_bound"]


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reps", type=int, default=200)
    p.add_argument("--n-jobs", type=int, default=-1)
    p.add_argument("--out", type=Path, default=Path("results/followup_pairs"))
    p.add_argument("--main", type=Path, default=Path("results/raw_results.csv.gz"))
    args = p.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    cfg = BenchmarkConfig(n_reps=args.reps, methods=METHODS)
    t0 = time.time()
    raw = run_benchmark(cfg, n_jobs=args.n_jobs)
    wall = time.time() - t0
    raw["at_bound"] = raw["at_bound"].astype(float)
    raw.to_csv(args.out / "raw_results.csv.gz", index=False)
    summ = summarize(raw, ["scenario", "budget", "method"], METRICS)
    summ.to_csv(args.out / "summary.csv", index=False)

    # Reproducibility: shared methods must equal the main study bit-for-bit.
    check = "main study not found"
    if args.main.exists():
        main_raw = pd.read_csv(args.main)
        keys = ["scenario", "rep", "method", "budget"]
        m = raw.merge(main_raw[[*keys, "rmse", "coverage95"]], on=keys, suffixes=("", "_main"))
        n_diff = int(((m.rmse - m.rmse_main).abs() > 1e-12).sum())
        check = f"{len(m)} shared rows compared with the main study, {n_diff} differ"

    md = [f"# Follow-up: close pairs (M = {args.reps})", "", f"Reproducibility: {check}.", ""]
    for met in ("coverage95", "rmse", "at_bound", "re_block"):
        t = summ.pivot_table(
            index="method", columns=["scenario", "budget"], values=f"{met}_mean", sort=False
        ).round(3)
        t.columns = [f"{s} B={b}" for s, b in t.columns]
        md += [f"## {met} (mean)", "", to_markdown(t.reset_index()), ""]
    pc = paired_comparison(raw, "rmse", "Maximin+OK")
    pcov = paired_comparison(raw, "coverage95", "Maximin+OK")
    md += [
        "## CRN-paired RMSE difference vs Maximin+OK",
        "",
        to_markdown(pc.round(4)),
        "",
        "## CRN-paired coverage difference vs Maximin+OK",
        "",
        to_markdown(pcov.round(4)),
        "",
    ]
    (args.out / "tables.md").write_text("\n".join(md))
    info = {"n_reps": args.reps, "wall_seconds": round(wall, 1), "reproducibility": check}
    (args.out / "run_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
