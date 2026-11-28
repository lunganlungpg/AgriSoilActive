# Changelog

All notable changes to this project are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the
project uses [Semantic Versioning](https://semver.org/).

## [0.2.0] — 2026-11-28

### Added
- Kriging with estimated geometric anisotropy (`Kriging(anisotropy=True)`, `ok_aniso`,
  `uk_aniso`) with equivalence and parameter-recovery tests.
- `scripts/run_followup.py` with the anisotropy (`--study aniso`) and larger-field
  (`--study large`, 40 × 20 plots) follow-up studies, M = 200 each; figures 11–12.
- `baselines.maximin_pairs`: maximin design with a share of close pairs for nugget estimation.
- `MethodSpec.design_kwargs`; `scripts/run_followup_pairs.py` follow-up experiment
  (M = 200, results in `results/followup_pairs/`, figures 9–10).

### Fixed
- mypy errors with the numpy/matplotlib stubs installed on Python 3.10; CI actions updated
  to Node 24 versions.

## [0.1.0] — 2026-11-28

### Added
- Mathematical specification with a validation matrix (`docs/mathematical_specification.md`).
- `field`: grid geometry; homogeneous, linear, quadratic, striping and hotspot trends;
  exponential, Matérn (ν = ½, 3/2, 5/2 and general) and Gaussian covariances with nugget
  guard; geometric anisotropy; nonstationary variance and range (Paciorek–Schervish);
  Cholesky-based symmetry and positive-definiteness validation; seven ready-made scenarios.
- `baselines`: simple random, systematic, stratified, maximin and Latin-hypercube designs.
- `surrogates`: ordinary and universal kriging (REML/ML, multi-start, warm start),
  2-D tensor-product P-splines (GCV, Bayesian intervals), random forest and gradient
  boosting with spatial features; unified `fit`/`predict`/`posterior_cov` interface and
  `FitInfo` diagnostics.
- `acquisition`: max-variance (ALM), IMSE/ALC, Krause mutual information, query-by-committee,
  hybrid uncertainty + space-filling, random; exact greedy batch-q conditioning.
- `active_loop`: pilot-to-budget engine with checkpoints, history recording and logged,
  never-discarded fit failures.
- `metrics`: RMSE, MAE, bias, R², hotspot F1, 95% coverage and width, closed-form CRPS,
  Monte Carlo standard errors (mean, paired difference, ratio).
- `downstream`: simulated v-treatment trial; relative efficiency of ANCOVA and map-guided
  blocking versus CRD and geometric blocking, with oracle reference.
- `benchmark`: SeedSequence-based, order-independent parallel Monte Carlo runner with
  common random numbers.
- `plotting`, `interactive`, `tables`, `report`, `cli`: publication figures, Plotly
  animation and benchmark explorer, Markdown/LaTeX tables, HTML reports,
  `agrisoilactive` command.
- R companion script (`R/agrisoilactive_figures.R`), runnable examples, tutorial,
  manuscript draft, CI for Python 3.10–3.13.

### Results
- Main benchmark (M = 200 per scenario; 30,600 evaluations; 43 min on 4 cores) with raw
  results, summary, figures (Python and R), tables and HTML reports in `results/` and `reports/`.
