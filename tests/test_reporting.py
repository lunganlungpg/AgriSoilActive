"""Smoke and correctness tests for plotting, interactive HTML, tables and the CLI."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest

from agrisoilactive import plotting as P
from agrisoilactive.active_loop import ActiveLearner
from agrisoilactive.benchmark import BenchmarkConfig, quick_methods, run_benchmark
from agrisoilactive.cli import main as cli_main
from agrisoilactive.field import FieldGrid, make_scenario
from agrisoilactive.metrics import summarize
from agrisoilactive.tables import failure_table, results_table, to_latex, to_markdown

GRID = FieldGrid(10, 6)
METRICS = ["rmse", "crps", "coverage95", "width95", "hotspot_f1", "re_block", "re_ancova",
           "re_block_oracle", "re_geo", "gain_block", "runtime_total"]  # fmt: skip


@pytest.fixture(scope="module")
def bench(tmp_path_factory):
    cfg = BenchmarkConfig(
        n_rows=10,
        n_cols=6,
        scenarios=("hotspot", "linear_gradient"),
        budgets=(14, 18),
        methods=quick_methods(),
        n_reps=3,
        pilot_size=8,
    )
    raw = run_benchmark(cfg)
    summ = summarize(
        raw, ["scenario", "budget", "method", "kind", "surrogate", "strategy"], METRICS
    )
    d = tmp_path_factory.mktemp("results")
    raw.to_csv(d / "raw_results.csv.gz", index=False)
    summ.to_csv(d / "summary.csv", index=False)
    return raw, summ, d


@pytest.fixture(scope="module")
def run():
    real = make_scenario("hotspot", GRID).simulate(np.random.default_rng(0))
    res = ActiveLearner("ok", "imse", 14, 8, record_history=True).run(
        real, np.random.default_rng(1)
    )
    return real, res


def test_static_figures(run, bench, tmp_path: Path) -> None:
    real, res = run
    _, summ, _ = bench
    cp = res.checkpoints[14]
    figs = {
        "recon": P.plot_reconstruction(real, cp.mean, cp.sd, cp.sampled, "t"),
        "gallery": P.plot_design_gallery(GRID, {"a": cp.sampled, "b": cp.sampled[:5]}),
        "steps": P.plot_acquisition_steps(GRID, res.history),
        "layout": P.plot_trial_layout(GRID, np.arange(GRID.n) // 4, np.arange(GRID.n) % 4),
        "curves": P.plot_learning_curves(summ, "rmse"),
        "dots": P.plot_method_dots(summ, "rmse"),
        "calib": P.plot_calibration(summ),
        "down": P.plot_downstream(summ),
        "rt": P.plot_runtime(summ),
    }
    for name, fig in figs.items():
        P.save_figure(fig, tmp_path / name, formats=("png",))
        assert (tmp_path / f"{name}.png").stat().st_size > 5000


def test_method_family() -> None:
    assert P.method_family("static", "rf") == "Static design"
    assert P.method_family("active", "ok") == "Active (Kriging)"
    assert P.method_family("active", "gbm") == "Active (other)"


def test_interactive_html(run, bench, tmp_path: Path) -> None:
    pytest.importorskip("plotly")
    from agrisoilactive.interactive import (
        animate_active_learning,
        benchmark_explorer,
        field_surface,
        write_report,
    )

    real, res = run
    _, summ, _ = bench
    anim = animate_active_learning(real, res)
    assert len(anim.frames) == len(res.history)
    exp = benchmark_explorer(summ, metrics=["rmse", "crps"])
    assert len(exp.data) == 2 * summ.method.nunique() * summ.scenario.nunique()
    page = write_report(
        tmp_path / "r.html",
        "T",
        [
            ("a", anim),
            ("b", field_surface(real)),
            ("c", pd.DataFrame({"x": [1]})),
            ("d", "<p>hi</p>"),
        ],
    )
    text = page.read_text()
    assert text.count('src="https://cdn.plot.ly') == 1 and "<table" in text and "<p>hi</p>" in text
    off = write_report(tmp_path / "o.html", "T", [("a", exp)], offline=True)
    assert 'src="https://cdn.plot.ly' not in off.read_text()
    with pytest.raises(ValueError):
        animate_active_learning(
            real, ActiveLearner("ok", "imse", 9, 8).run(real, np.random.default_rng(0))
        )


def test_tables(bench) -> None:
    raw, summ, _ = bench
    t = results_table(summ, "rmse", 18)
    assert list(t.columns) == ["method", "hotspot", "linear gradient"]
    assert sum("**" in str(v) for v in t["hotspot"]) == 1
    md = to_markdown(t)
    assert md.startswith("| method |") and md.count("\n") == len(t) + 1
    tex = to_latex(t, "cap", "tab:x")
    assert r"\textbf{" in tex and r"\toprule" in tex and "tab:x" in tex
    ft = failure_table(raw)
    assert set(ft.method) == set(raw.method)
    assert (ft.final_fit_failed >= 0).all()


def test_cli(bench, tmp_path: Path, capsys) -> None:
    assert cli_main(["scenarios"]) == 0
    assert "hotspot" in capsys.readouterr().out
    assert cli_main(["demo", "--out", str(tmp_path / "demo"), "--budget", "14", "--no-html"]) == 0
    assert (tmp_path / "demo" / "reconstruction.png").exists()
    _, _, d = bench
    assert cli_main(["report", "--results", str(d), "--out", str(tmp_path / "rep")]) == 0
    assert (tmp_path / "rep" / "benchmark_report.html").exists()
    assert (tmp_path / "rep" / "tables" / "tables.md").exists()
