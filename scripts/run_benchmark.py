#!/usr/bin/env python
"""Run the AgriSoilActive Monte Carlo benchmark and save raw results.

Examples
--------
Quick smoke run (about a minute)::

    python scripts/run_benchmark.py --quick

Main study of the manuscript (M = 200, all 4 cores)::

    python scripts/run_benchmark.py --reps 200 --n-jobs 4 --out results

Outputs (in ``--out``):

* ``raw_results.csv.gz`` – one row per scenario x replicate x method x budget
* ``summary.csv``        – means, MCSE, valid/failed counts per group
* ``config.json``        – full configuration (re-run with ``--config``)
* ``run_info.json``      – software versions, wall-clock time, hardware
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn

from agrisoilactive import __version__
from agrisoilactive.benchmark import (
    BenchmarkConfig,
    default_methods,
    quick_methods,
    run_benchmark,
)
from agrisoilactive.metrics import summarize

METRICS = [
    "rmse", "mae", "bias", "r2", "hotspot_f1", "coverage95", "width95", "crps",
    "re_ancova", "re_block", "re_geo", "re_ancova_oracle", "re_block_oracle",
    "gain_ancova", "gain_block", "runtime_total", "runtime_per_step",
    "n_fit_failures", "fit_failed", "at_bound",
]  # fmt: skip


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--reps", type=int, default=200, help="Monte Carlo replicates M")
    p.add_argument("--n-jobs", type=int, default=-1, help="parallel workers (-1 = all cores)")
    p.add_argument("--out", type=Path, default=Path("results"))
    p.add_argument("--quick", action="store_true", help="tiny smoke-test configuration")
    p.add_argument("--seed", type=int, default=20260101)
    p.add_argument("--chunk", type=int, default=25, help="replicates per checkpoint file")
    args = p.parse_args(argv)

    if args.quick:
        cfg = BenchmarkConfig(
            n_reps=min(args.reps, 4), methods=quick_methods(), seed=args.seed, budgets=(20, 35)
        )
    else:
        cfg = BenchmarkConfig(n_reps=args.reps, methods=default_methods(), seed=args.seed)
    args.out.mkdir(parents=True, exist_ok=True)
    part_dir = args.out / "_partial"
    part_dir.mkdir(exist_ok=True)
    (args.out / "config.json").write_text(json.dumps(cfg.to_dict(), indent=2, default=str))

    t0 = time.time()
    frames = []
    for start in range(0, cfg.n_reps, args.chunk):
        reps = list(range(start, min(start + args.chunk, cfg.n_reps)))
        part = part_dir / f"reps_{reps[0]:04d}_{reps[-1]:04d}.csv.gz"
        if part.exists():  # resume support
            frames.append(pd.read_csv(part))
            print(f"[resume] {part.name}", flush=True)
            continue
        df = run_benchmark(replace(cfg), n_jobs=args.n_jobs, reps=reps)
        df.to_csv(part, index=False)
        frames.append(df)
        print(f"reps {reps[0]}-{reps[-1]} done  elapsed {time.time() - t0:7.1f}s", flush=True)
    raw = pd.concat(frames, ignore_index=True)
    raw = raw.sort_values(["scenario", "budget", "method", "rep"]).reset_index(drop=True)
    raw.to_csv(args.out / "raw_results.csv.gz", index=False)
    metrics = [m for m in METRICS if m in raw.columns]
    raw[["fit_failed", "at_bound"]] = raw[["fit_failed", "at_bound"]].astype(float)
    summ = summarize(
        raw, ["scenario", "budget", "method", "kind", "surrogate", "strategy"], metrics
    )
    summ.to_csv(args.out / "summary.csv", index=False)
    info = {
        "agrisoilactive": __version__, "python": sys.version, "numpy": np.__version__,
        "scipy": scipy.__version__, "sklearn": sklearn.__version__, "pandas": pd.__version__,
        "platform": platform.platform(), "n_jobs": args.n_jobs, "n_reps": cfg.n_reps,
        "wall_seconds": round(time.time() - t0, 1), "n_rows_raw": len(raw),
    }  # fmt: skip
    (args.out / "run_info.json").write_text(json.dumps(info, indent=2))
    print(json.dumps(info, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
