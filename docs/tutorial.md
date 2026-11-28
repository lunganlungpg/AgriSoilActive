# Learn AgriSoilActive in 15 minutes

This tutorial assumes you know basic Python and have heard of a soil test.
No geostatistics background is needed: every idea is explained in one or two
sentences, and the [glossary](#glossary) at the end defines the jargon.

---

## 0. Install

```bash
git clone https://github.com/lunganlungpg/AgriSoilActive.git
cd AgriSoilActive
pip install -e ".[interactive]"
```

Check it works (writes a folder of figures and an HTML page):

```bash
agrisoilactive demo
```

---

## 1. The problem in one picture

You manage a field of 200 plots and want a map of, say, phosphorus. Each lab
analysis costs money, so you can only afford **B = 30** samples. Where should
you take them?

* **Classical answer:** spread them out evenly (grid, stratified, maximin).
* **Active-learning answer:** take a few, fit a model, then keep sampling where
  the model is *least sure*, refitting each time.

AgriSoilActive lets you test both answers on thousands of realistic simulated
fields, where the true map is known, so you can measure which one wins and by
how much.

---

## 2. Make a field

```python
import numpy as np
from agrisoilactive import FieldGrid, make_scenario

grid = FieldGrid(n_rows=20, n_cols=10)  # 200 plots, 1 m apart
field = make_scenario("hotspot", grid).simulate(np.random.default_rng(1))

field.Z  # true fertility of every plot (you never see this in real life)
field.observe([0, 5, 17])  # what the lab would report for plots 0, 5 and 17
```

Built-in scenarios (`agrisoilactive scenarios` lists them):

| scenario | what it mimics |
|---|---|
| `homogeneous` | a field with only random patchiness |
| `linear_gradient` | fertility rising from one side to the other (slope, old fence line) |
| `quadratic` | a dome or bowl (centre pivot, old homestead) |
| `striped` | stripes from past tillage or spreader passes |
| `hotspot` | two sharp hotspots (manure heaps, animal camps) |
| `anisotropic_matern` | patches stretched in one direction (drainage lines) |
| `nonstationary` | patchiness that changes across the field |

Want your own? Combine pieces:

```python
from agrisoilactive.field import (
    CompositeTrend,
    CovarianceModel,
    FieldScenario,
    HotspotTrend,
    LinearTrend,
)

my = FieldScenario(
    grid,
    mu=30.0,
    trend=CompositeTrend((LinearTrend(5.0, angle_deg=90), HotspotTrend())),
    covariance=CovarianceModel("matern", sill=1.0, range_=3.0, nu=1.5),
    sigma_lab=0.4,  # lab measurement error (SD)
)
```

The covariance matrix is checked automatically: if it is not valid
(not symmetric or not positive definite), you get a `CovarianceError`
instead of a silently wrong simulation.

---

## 3. Classical sampling designs

```python
from agrisoilactive.baselines import get_design

idx = get_design("maximin")(grid, 30, np.random.default_rng(0))  # 30 plot numbers
```

Available: `srs` (random), `systematic` (regular grid), `stratified`
(one per block), `maximin` (as spread out as possible), `lhs` (Latin hypercube).

---

## 4. Turn samples into a map (surrogate models)

```python
from agrisoilactive import make_surrogate

model = make_surrogate("ok").fit(grid.coords[idx], field.observe(idx))
mean, sd = model.predict(grid.coords, return_std=True)  # map + its uncertainty
```

| name | model | good at |
|---|---|---|
| `ok` | ordinary kriging | the standard geostatistical map |
| `uk` / `uk2` | universal kriging (linear / quadratic trend) | fields with a gradient |
| `ok_aniso` / `uk_aniso` | kriging that also learns the direction patches are stretched in | drainage lines, tillage direction |
| `pspline` | 2-D penalised splines | smooth surfaces |
| `rf` | random forest + spatial features | flexible, little tuning |
| `gbm` | gradient boosting ensemble | flexible, non-smooth patterns |

Every model reports `model.fit_info`, which says whether its optimiser
converged. Failures are recorded, never hidden.

---

## 5. Active learning

```python
from agrisoilactive import ActiveLearner

learner = ActiveLearner(surrogate="ok", acquisition="imse", budget=30, pilot_size=10)
result = learner.run(field, np.random.default_rng(2))
final = result.checkpoints[30]  # .mean, .sd, .sampled, .fit_info
```

Acquisition rules (how the next sample is chosen):

| name | rule in plain words |
|---|---|
| `variance` | sample where the map is most uncertain |
| `imse` | sample where it reduces the *total* uncertainty of the whole map most |
| `mi` | like `imse`, but avoids edges that are well predicted by nearby unsampled plots |
| `qbc` | sample where an ensemble of models disagrees most (for `rf`/`gbm`) |
| `hybrid` | uncertainty + distance to existing samples (prevents clumping) |
| `random` | random, for reference |

Batch sampling, when the lab takes samples in groups: `batch_size=5`.

---

## 6. Score the map

```python
from agrisoilactive.metrics import field_metrics

field_metrics(field.Z, final.mean, final.sd)
# {'rmse': ..., 'mae': ..., 'bias': ..., 'r2': ..., 'hotspot_f1': ...,
#  'coverage95': ..., 'width95': ..., 'crps': ...}
```

* **RMSE / MAE**: typical error of the map (lower is better).
* **hotspot F1**: did we find the richest 10% of plots? (1 = perfectly).
* **coverage95**: share of plots whose true value lies inside the 95% band
  (should be about 0.95; lower means the map is over-confident).
* **CRPS**: one number that rewards being accurate *and* honest about uncertainty.

---

## 7. Is a better map worth it for my experiment?

```python
from agrisoilactive.downstream import evaluate_downstream

evaluate_downstream(field.Z, final.mean, grid, np.random.default_rng(3))
```

This lays out a simulated 4-treatment trial and reports how much more precise
it becomes when you use the map to form blocks (`re_block`) or as a
covariate (`re_ancova`), compared with no map at all. An RE of 2 means the
same precision with half the plots.

---

## 8. Run a full Monte Carlo study

```bash
python scripts/run_benchmark.py --quick                 # 1-minute smoke test
python scripts/run_benchmark.py --reps 200 --n-jobs 4   # the manuscript study (~45 min)
agrisoilactive report --results results --out reports   # figures, tables, HTML
Rscript R/agrisoilactive_figures.R                      # same figures in ggplot2
```

Results are reproducible bit-for-bit: the same seed gives the same numbers on
1 core or 64 cores.

---

## Glossary

* **Acquisition function**: the rule that scores every unsampled plot; the
  highest score is sampled next.
* **Anisotropy**: spatial patterns stretched more in one direction than another.
* **Budget (B)**: total number of lab samples you can afford. **Pilot (B0)**: the
  first samples taken before the model starts choosing.
* **Common random numbers (CRN)**: all methods are tested on the same simulated
  fields and lab errors, so differences are due to the methods, not luck.
* **Covariance / variogram**: how similar two plots are as a function of the
  distance between them. **Range**: distance beyond which plots are nearly
  unrelated. **Sill**: total variance. **Nugget**: variance at zero distance
  (lab error plus very short-range variation).
* **Kriging**: the best linear unbiased map under a covariance model; also
  gives an uncertainty for every plot.
* **MCSE (Monte Carlo standard error)**: how much a simulation average would
  change if you re-ran the study with new random fields.
* **Positive definite**: the mathematical condition that makes a covariance
  matrix valid; checked with a Cholesky factorisation.
* **REML**: restricted maximum likelihood; a way to estimate covariance
  parameters from the samples.
* **Relative efficiency (RE)**: how many times smaller the error variance of a
  trial becomes compared with a completely randomised design.
