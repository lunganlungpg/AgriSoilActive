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

grid = FieldGrid(20, 10)  # 200 plots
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

## Key results (M = 200 simulated fields per scenario)

Field of 20 × 10 plots, budgets B = 20, 35 and 50, three field types, 17 strategy/model
combinations, common random numbers. Differences are CRN-paired versus *Maximin + ordinary
kriging* and are given as mean (Monte Carlo SE). Full tables: [`reports/tables/tables.md`](reports/tables/tables.md).

1. **Active learning helps only when the budget is very small.** At B = 20, IMSE active
   learning with kriging lowered RMSE by 0.068 (0.017) on the hotspot field (−6.5%) and by
   0.031 (0.011) on the anisotropic field. By B = 50 every kriging-based active rule
   was within ±0.013 of Maximin, i.e. the advantage disappears.
2. **A good space-filling design is a strong baseline.** At B = 50, systematic and maximin
   designs matched every active rule (all paired differences within ±0.013); at B = 35 only the
   anisotropic field still showed a small IMSE advantage (−0.015 (0.007)). Simple random
   sampling was clearly worse (+0.046 to +0.088 RMSE at B = 50).
3. **Pure max-variance sampling is the weakest kriging rule.** It drifts to the field edges and
   was worse than IMSE on the hotspot (+0.039 (0.016) at B = 20) and gradient fields.
4. **The model matters more than the sampling rule.** At B = 50, random forest / boosting with
   query-by-committee had 13–42% higher RMSE than kriging; universal kriging reduced RMSE on the
   gradient field by 0.028 (0.006).
5. **Kriging intervals are over-confident**: 95% intervals covered only 79–86% of plots for
   maximin, systematic and active designs at B = 50. In 25% (random) to 43–47% (maximin, systematic, active) of fits REML put the
   nugget at zero; those fits covered just 67–76%, versus 83–89% for the others. Designs without
   close pairs of samples cannot estimate the nugget.
6. **A good map makes field trials much more precise.** Blocking a 4-treatment trial on a
   B = 50 maximin, systematic or active-learning kriging map gave a relative efficiency of
   2.9–4.2 versus a completely randomised design (geometric blocks: 2.2–3.6; perfect map: 4.9–5.0), recovering
   about half of the attainable gain on the patchy fields and ~78% on the gradient field.
7. **Cost:** active kriging took ~1.3 s per field (≈0.03 s per step) versus 0.03–0.2 s for
   static designs. No fit failed; 0.2% of kriging and 3.2% of P-spline step fits ended without
   optimiser convergence and are reported, not dropped.

8. **Follow-up: close sample pairs partly fix the over-confidence** (`scripts/run_followup_pairs.py`,
   M = 200). Spending 20% of a maximin budget on samples next to existing ones raised coverage by
   4–7 percentage points on the hotspot and anisotropic fields at every budget (paired MCSE ≈ 0.01)
   and cut boundary-nugget fits at B = 50 from 26% to 9% (anisotropic) and 53% to 21% (hotspot).
   The price was up to 0.045 RMSE (4–6%) on the hotspot field, and coverage still peaked at ≈0.90.
   On the gradient field pairs did nothing: there the shortfall is not a nugget problem.
   ![Coverage with close pairs](reports/figures/fig9_pairs_coverage.png)

9. **Follow-up: anisotropic kriging helps only where the field really is directional**
   (`scripts/run_followup.py --study aniso`, M = 200). Estimating the direction and stretch of
   spatial patterns (`ok_aniso`) cut RMSE on the anisotropic field by 5–11% at every budget
   (B = 50: −0.049 (0.006)) and raised map-guided trial efficiency by 0.11–0.24. On fields
   without a preferred direction it overfit: +0.186 (0.019) RMSE (+18%) on the hotspot field at
   B = 20, shrinking to +0.016 at B = 50. Pairing it with IMSE active learning added nothing.
   ![Anisotropic kriging](reports/figures/fig11_aniso_rmse.png)
10. **Follow-up: on a 4× larger field the active-learning advantage largely disappears**
   (`--study large`: 40 × 20 = 800 plots, same budget *fractions*, pilot 40, q = 5, M = 200). At a
   10% budget (80 samples) IMSE beat maximin by only −0.017 (0.008) RMSE (−2%) on the hotspot field
   and not significantly elsewhere, and a systematic grid did as well. At 17.5–25% active learning
   was 0–2% better than maximin and equal to systematic sampling (within ±0.007). The small-budget gain on the
   200-plot field therefore reflects a small *absolute* sample (≈ 20 points), where covariance
   parameters are still being learned, not a small fraction of the field.
   ![Larger field](reports/figures/fig12_large_field_rmse.png)

**Practical message:** for fields of this size, a well-spread (systematic or maximin) sample
with kriging gets you essentially all of what active learning offers. IMSE active learning is worth
the extra rounds of laboratory turnaround only when the total sample is very small (about 20
samples), and anisotropic kriging only when you expect directional patterns and have ≥ 35 samples.
Add a few closely spaced sample pairs if you need honest uncertainty.


## Reproduce everything

```bash
pip install -e ".[dev]"
pytest                                                  # ~240 tests, ~2 min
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
