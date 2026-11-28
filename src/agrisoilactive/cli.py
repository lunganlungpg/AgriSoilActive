"""Command-line interface: ``agrisoilactive <command>``.

Commands
--------
``demo``       run one active-learning example and write figures + an HTML page
``scenarios``  list the built-in field scenarios
``report``     build figures, tables and the HTML report from saved benchmark results
"""

from __future__ import annotations

import argparse

from .field import SCENARIOS


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        prog="agrisoilactive",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = p.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("demo", help="run a small example with figures")
    d.add_argument("--scenario", default="hotspot", choices=SCENARIOS)
    d.add_argument("--budget", type=int, default=30)
    d.add_argument("--seed", type=int, default=1)
    d.add_argument("--out", default="demo_output")
    d.add_argument("--no-html", action="store_true", help="skip the interactive HTML page")
    sub.add_parser("scenarios", help="list built-in scenarios")
    r = sub.add_parser("report", help="figures/tables/HTML from benchmark results")
    r.add_argument("--results", default="results")
    r.add_argument("--out", default="reports")
    args = p.parse_args(argv)

    if args.cmd == "scenarios":
        for s in SCENARIOS:
            print(s)
        return 0
    if args.cmd == "demo":
        from .report import demo

        out = demo(args.out, args.scenario, args.budget, args.seed, not args.no_html)
        print("Map accuracy:")
        for k, v in out["metrics"].items():
            print(f"  {k:12s} {v:8.4f}")
        print("Files written:")
        for f in out["files"]:
            print("  " + f)
        return 0
    from .report import benchmark_report

    for f in benchmark_report(args.results, args.out):
        print(f)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
