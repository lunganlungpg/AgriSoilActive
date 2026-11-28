#!/usr/bin/env python
"""Follow-up experiments to the main benchmark.

``--study aniso``
    Does estimating geometric anisotropy help? Ordinary kriging with and without
    anisotropy, under a maximin design and under IMSE active learning, on the main
    20 x 10 field (same seed, scenarios, budgets as the main study).

``--study large``
    Does active learning's small-budget advantage hold on a larger field?
    40 x 20 = 800 plots with budgets at the same *fractions* of the field as the main
    study (pilot 5%; B = 10%, 17.5%, 25% -> 40, 80, 140, 200 samples). Active methods
    use batches of q = 5 (in the main study q = 5 matched q = 1).

Shared methods are checked against the main study where the setting is identical.

    python scripts/run_followup.py --study aniso --reps 200 --n-jobs 4
    python scripts/run_followup.py --study large --reps 200 --n-jobs 4
"""

from __future__ import annotations

import argparse
import json
import time
from dataclasses import replace
from pathlib import Path

import pandas as pd

from agrisoilactive.benchmark import BenchmarkConfig, MethodSpec, run_benchmark
from agrisoilactive.downstream import TrialConfig
from agrisoilactive.metrics import paired_comparison, summarize
from agrisoilactive.tables import to_markdown

METRICS = ["rmse", "crps", "coverage95", "width95", "hotspot_f1", "re_block", "at_bound",
           "runtime_total"]  # fmt: skip


def study_config(study: str, reps: int) -> BenchmarkConfig:
    if study == "aniso":
        methods = [
            MethodSpec("Maximin+OK", "static", "maximin", "ok"),
            MethodSpec("Maximin+OK-aniso", "static", "maximin", "ok_aniso"),
            MethodSpec("AL-IMSE+OK", "active", "imse", "ok"),
            MethodSpec("AL-IMSE+OK-aniso", "active", "imse", "ok_aniso"),
        ]
        return BenchmarkConfig(n_reps=reps, methods=methods)
    if study == "large":
        methods = [
            MethodSpec("SRS+OK", "static", "srs", "ok"),
            MethodSpec("Systematic+OK", "static", "systematic", "ok"),
            MethodSpec("Maximin+OK", "static", "maximin", "ok"),
            MethodSpec("AL-IMSE+OK(q=5)", "active", "imse", "ok", batch_size=5),
            MethodSpec("AL-MI+OK(q=5)", "active", "mi", "ok", batch_size=5),
        ]
        return BenchmarkConfig(
            n_rows=40, n_cols=20, budgets=(80, 140, 200), pilot_size=40, n_reps=reps,
            methods=methods, trial=TrialConfig(n_randomisations=10),
        )  # fmt: skip
    raise SystemExit(f"unknown study {study!r}")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--study", required=True, choices=["aniso", "large"])
    p.add_argument("--reps", type=int, default=200)
    p.add_argument("--n-jobs", type=int, default=-1)
    p.add_argument("--chunk", type=int, default=25)
    p.add_argument("--out", type=Path, default=None)
    p.add_argument("--main", type=Path, default=Path("results/raw_results.csv.gz"))
    args = p.parse_args(argv)
    out = args.out or Path("results") / f"followup_{args.study}"
    part_dir = out / "_partial"
    part_dir.mkdir(parents=True, exist_ok=True)
    cfg = study_config(args.study, args.reps)
    (out / "config.json").write_text(json.dumps(cfg.to_dict(), indent=2, default=str))

    t0 = time.time()
    frames = []
    for start in range(0, cfg.n_reps, args.chunk):
        reps = list(range(start, min(start + args.chunk, cfg.n_reps)))
        part = part_dir / f"reps_{reps[0]:04d}_{reps[-1]:04d}.csv.gz"
        if part.exists():  # resume
            frames.append(pd.read_csv(part))
            continue
        df = run_benchmark(replace(cfg), n_jobs=args.n_jobs, reps=reps)
        df.to_csv(part, index=False)
        frames.append(df)
        print(f"reps {reps[0]}-{reps[-1]} done  elapsed {time.time() - t0:7.1f}s", flush=True)
    raw = pd.concat(frames, ignore_index=True)
    raw["at_bound"] = raw["at_bound"].astype(float)
    raw.to_csv(out / "raw_results.csv.gz", index=False)
    summ = summarize(raw, ["scenario", "budget", "method", "kind", "surrogate", "strategy"],
                     METRICS)  # fmt: skip
    summ.to_csv(out / "summary.csv", index=False)

    check = "not applicable (different field)"
    if args.study == "aniso" and args.main.exists():
        main_raw = pd.read_csv(args.main)
        keys = ["scenario", "rep", "method", "budget"]
        m = raw.merge(main_raw[[*keys, "rmse"]], on=keys, suffixes=("", "_main"))
        n_diff = int(((m.rmse - m.rmse_main).abs() > 1e-12).sum())
        check = f"{len(m)} shared rows compared with the main study, {n_diff} differ"

    md = [f"# Follow-up '{args.study}' (M = {cfg.n_reps})", "",
          f"Field {cfg.n_rows} x {cfg.n_cols}; budgets {list(cfg.budgets)}; "
          f"pilot {cfg.pilot_size}. Reproducibility: {check}.", ""]  # fmt: skip
    for met in ("rmse", "coverage95", "crps", "hotspot_f1", "re_block", "at_bound"):
        t = summ.pivot_table(index="method", columns=["scenario", "budget"],
                             values=f"{met}_mean", sort=False).round(3)  # fmt: skip
        t.columns = [f"{s} B={b}" for s, b in t.columns]
        md += [f"## {met} (mean)", "", to_markdown(t.reset_index()), ""]
    for met in ("rmse", "coverage95"):
        pc = paired_comparison(raw, met, "Maximin+OK")
        md += [f"## CRN-paired {met} difference vs Maximin+OK", "", to_markdown(pc.round(4)), ""]
    (out / "tables.md").write_text("\n".join(md))
    info = {"study": args.study, "n_reps": cfg.n_reps, "wall_seconds": round(time.time() - t0, 1),
            "reproducibility": check}  # fmt: skip
    (out / "run_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
