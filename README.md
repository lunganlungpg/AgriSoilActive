# AgriSoilActive

**Where should I take my soil samples?** AgriSoilActive is a research-grade, easy-to-learn
Python framework for comparing *space-filling* and *active-learning* soil-sampling strategies
on simulated fields, mapping soil fertility with kriging, P-splines or machine learning, and
checking whether a better map actually gives a more precise field experiment.

[![CI](https://github.com/lunganlungpg/AgriSoilActive/actions/workflows/ci.yml/badge.svg)](https://github.com/lunganlungpg/AgriSoilActive/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.10%E2%80%933.13-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

<p align="center">
  <img src="reports/figures/demo_reconstruction.png" width="92%" alt="True fertility, reconstructed map with sample locations, predictive uncertainty and error for a hotspot field">
</p>

---

## Why

A lab budget of `B` samples is far smaller than the number of plots `N`. Random or regular
grids waste samples in uniform areas and can miss sharp gradients and hotspots. *Active
learning* promises to fix this by sampling where a model is most uncertain. This package lets
you test that promise rigorously: thousands of simulated fields with a known truth, fair
comparisons using common random numbers, Monte Carlo standard errors on every number, and
no silently dropped model failures.

## Install

```bash
git clone https://github.com/lunganlungpg/AgriSoilActive.git
cd AgriSoilActive
pip install -e ".[interactive]"     # add ,dev for tests/linting
```

## Try it in one command

```bash
agrisoilactive demo                  # figures + an interactive HTML page in ./demo_output
```

## Five-line tour

```python
import numpy as np
from agrisoilactive import ActiveLearner, FieldGrid, make_scenario
from agrisoilactive.metrics import field_metrics

grid = FieldGrid(20, 10)                                                    # 200 plots
field = make_scenario("hotspot", grid).simulate(np.random.default_rng(1))  # true map + lab noise
res = ActiveLearner("ok", "imse", budget=30, pilot_size=10).run(field, np.random.default_rng(2))
print(field_metrics(field.Z, res.checkpoints[30].mean, res.checkpoints[30].sd))
```

New to geostatistics? Start with **[docs/tutorial.md](docs/tutorial.md)** (15 minutes, with a
glossary), then run the scripts in [`examples/`](examples):

| example | what you learn |
|---|---|
| `01_quickstart.py` | simulate → sample → map → score → plot |
| `02_compare_designs.py` | a fair design comparison with Monte Carlo standard errors |
| `03_interactive_animation.py` | watch active learning choose samples in your browser |
| `04_downstream_trial.py` | does a better map give a more precise field trial? |

## What is inside

| module | contents |
|---|---|
| `field` | grids; linear, quadratic, striped and hotspot trends; exponential, Matérn, Gaussian covariances; anisotropy; nonstationary variance and range; Cholesky validation; 7 scenarios |
| `baselines` | simple random, systematic, stratified, maximin, Latin hypercube |
| `surrogates` | ordinary and universal kriging (REML/ML), 2-D P-splines (GCV), random forest, gradient boosting — one `fit` / `predict(return_std=True)` interface |
| `acquisition` | max variance, IMSE/ALC, mutual information, query-by-committee, hybrid uncertainty + space-filling; exact batch-q |
| `active_loop` | pilot → budget engine with checkpoints and logged failures |
| `metrics` | RMSE, MAE, bias, R², hotspot F1, coverage, interval width, CRPS, MCSE |
| `downstream` | relative efficiency of map-guided blocking / ANCOVA in a simulated trial |
| `benchmark` | reproducible parallel Monte Carlo runner (common random numbers) |
| `plotting` · `interactive` · `tables` | publication figures, Plotly animations and dashboards, Markdown/LaTeX tables |
| `R/` | ggplot2 versions of the main figures and a paired comparison, from the same CSVs |

## Gallery

<table>
<tr>
<td width="50%"><img src="reports/figures/demo_design_gallery.png" alt="Sampling layouts of six designs on one field"><br><sub>Six ways to place 30 samples on the same field.</sub></td>
<td width="50%"><img src="reports/figures/demo_acquisition_steps.png" alt="Acquisition surface at four steps of active learning"><br><sub>The IMSE acquisition surface; red rings mark the next sample.</sub></td>
</tr>
<tr>
<td><img src="reports/figures/fig1_learning_rmse.png" alt="RMSE against budget for six methods in three scenarios"><br><sub>Learning curves (mean ± 2 MCSE, M = 200).</sub></td>
<td><img src="reports/figures/demo_trial_layout.png" width="60%" alt="Field-trial layout with blocks formed from the fertility map"><br><sub>A 4-treatment RCBD whose blocks follow the map.</sub></td>
</tr>
</table>

Interactive pages (download and open in a browser):
[`reports/benchmark_report.html`](reports/benchmark_report.html) ·
[`reports/demo_report.html`](reports/demo_report.html)

<!-- RESULTS-README -->

## Reproduce everything

```bash
pip install -e ".[dev]"
pytest                                                  # ~300 tests, ~2 min
ruff check . && mypy                                    # lint + types
python scripts/run_benchmark.py --reps 200 --n-jobs 4   # main study
python scripts/make_figures.py                          # figures, tables, HTML
Rscript R/agrisoilactive_figures.R                      # optional, needs ggplot2
```

The same seed gives bit-identical results on 1 or many cores. The full mathematical
specification, with every formula linked to a test, is in
[`docs/mathematical_specification.md`](docs/mathematical_specification.md); the manuscript
draft is in [`docs/manuscript_draft.md`](docs/manuscript_draft.md).

## Citing

See [`CITATION.cff`](CITATION.cff).

## License

MIT — see [`LICENSE`](LICENSE).
