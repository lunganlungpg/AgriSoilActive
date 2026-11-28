# Does active learning pay for soil sampling? A reproducible Monte Carlo comparison of adaptive and space-filling designs for fertility mapping and field-trial blocking

*Draft manuscript — AgriSoilActive v0.1.0. All numbers in this draft are produced by
`scripts/run_benchmark.py` and `scripts/make_figures.py` in this repository; nothing has
been typed in by hand. Tables referenced here live in `reports/tables/`.*

## Abstract

<!-- RESULTS-ABSTRACT -->

## 1. Introduction

Before laying out a field experiment, or before variable-rate fertiliser
application, agronomists need a map of soil fertility (P, K, pH, organic
carbon, …). Laboratory analyses are the bottleneck: a budget of $B$ samples
is usually far smaller than the number of plots $N$. Two families of
strategies compete for that budget. *Static, space-filling* designs
(systematic grids, stratified random, maximin and Latin-hypercube designs)
spread the samples evenly before any data are seen (Brus 2019). *Sequential
active-learning* designs start from a small pilot sample, fit a surrogate
model, and repeatedly place the next sample where an acquisition function
(predictive variance, integrated mean squared error, mutual information or
committee disagreement) promises the largest gain (MacKay 1992; Cohn 1996;
Krause et al. 2008; Settles 2009; Gramacy 2020).

Active learning is often presented as a way to “sample smarter”. For
Gaussian-process (kriging) surrogates, however, the posterior variance does
not depend on the observed values once the covariance parameters are fixed;
variance-based acquisition then reduces to a deterministic space-filling rule,
and any adaptivity enters only through re-estimation of the covariance
parameters. Whether that adaptivity helps or hurts at the small budgets used
in practice ($B = 20$–$50$) is an empirical question, and so is whether
improvements in map accuracy carry over to the quantity that matters to the
experimenter: the precision of a subsequent field trial whose blocks or
covariates are built from the map (Gilmour et al. 1997).

We contribute (i) an open, tested Python framework, *AgriSoilActive*, that
simulates heterogeneous fertility fields, implements five static designs,
five acquisition functions, kriging, P-spline and tree-ensemble surrogates,
and evaluates accuracy, calibration and downstream design utility under
common random numbers with Monte Carlo standard errors; and (ii) a
pre-specified benchmark across three contrasting field types.

## 2. Methods

The full mathematical specification, with every formula mapped to a unit test,
is given in `docs/mathematical_specification.md`; we summarise it here.

### 2.1 Simulated fields

Fields are $20\times10$ grids of 1-m plots ($N=200$). The latent fertility is
$Z(\mathbf s)=\mu+f(\mathbf s)+\eta(\mathbf s)$ and laboratory measurements are
$y=Z+\epsilon$, $\epsilon\sim\mathcal N(0,0.5^2)$. Three scenarios were
pre-specified:

* **linear gradient** — planar trend of amplitude 6 at 60°, plus a Matérn
  ($\nu=3/2$, range 3, sill 1) process;
* **hotspot** — two Gaussian hotspots (heights 6 and 4, widths 1.5 and 2 m) on an
  exponential process (range 3, sill 0.8);
* **anisotropic Matérn** — no trend; Matérn $\nu=5/2$, sill 2, range 8 along a
  major axis at 30°, minor/major range ratio 0.3.

All covariance matrices were verified to be symmetric and strictly positive
definite by Cholesky factorisation before simulation.

### 2.2 Sampling strategies and surrogates

*Static designs* — simple random (SRS), systematic with random start,
stratified (one plot per compact stratum), maximin (greedy farthest-point plus
exchange; Johnson et al. 1990) and Latin hypercube (McKay et al. 1979),
each followed by ordinary kriging (OK). Maximin was additionally paired with
universal kriging (UK, linear drift), a tensor-product P-spline, a random
forest (RF; Breiman 2001) and a gradient-boosting ensemble (GBM; Friedman 2001).

*Active learning* — a maximin pilot of $B_0=10$ plots shared by all active
methods within a replicate, followed by one-at-a-time acquisition with
max-variance (ALM), IMSE/ALC, mutual information (MI) and a hybrid
variance + distance rule ($w=0.5$) under OK; IMSE with batch size $q=5$
under OK; IMSE under the P-spline; and query-by-committee with $q=5$ under RF
and GBM. Kriging covariance parameters (Matérn $\nu=3/2$, range, sill,
nugget) were re-estimated by REML at every step with multi-start L-BFGS-B
and a warm start. Active runs were evaluated at $B\in\{20,35,50\}$ from a
single trajectory (the acquisition rule does not depend on $B$).

### 2.3 Outcomes

Reconstruction: RMSE, MAE, bias and $R^2$ of the predicted latent field over
all 200 plots; hotspot F1 for the top decile. Calibration: empirical coverage
of nominal 95% intervals, mean interval width, Gaussian CRPS. Downstream
utility: a 4-treatment trial on all plots with
$Y=\tau_t+\gamma(Z-\bar Z)+e$, $\gamma=1$, $\sigma_e=0.5\,\mathrm{sd}(Z)$;
relative efficiency (RE) versus a completely randomised design (CRD) of an
RCBD whose blocks group plots of similar predicted fertility, of ANCOVA on
the map, and of conventional geometric blocks (no map); the same quantities
with the true $Z$ give an oracle upper bound. Each replicate averages 20 trial
randomisations. Runtime and every fit failure, non-converged optimisation
and boundary optimum were recorded.

### 2.4 Monte Carlo design

$M=200$ replicates per scenario. Each replicate draws its field, laboratory
errors, pilot and trial randomisations from `numpy.random.SeedSequence`
streams keyed by integers (seed, replicate, scenario, method, budget), so all
methods share common random numbers and results are identical for any number
of parallel workers (verified by a unit test). We report means with Monte
Carlo standard errors (MCSE; Morris et al. 2019), and CRN-paired differences
against the reference *Maximin + OK*.

## 3. Results

<!-- RESULTS -->

## 4. Discussion

<!-- DISCUSSION -->

## 5. Software and reproducibility

```bash
pip install -e ".[dev]"
pytest                                           # unit tests incl. calibration & reproducibility
python scripts/run_benchmark.py --reps 200 --n-jobs 4
python scripts/make_figures.py
Rscript R/agrisoilactive_figures.R               # optional ggplot2 versions
```

## References

* Breiman, L. (2001). Random forests. *Machine Learning* 45, 5–32.
* Brus, D.J. (2019). Sampling for digital soil mapping: a tutorial supported by R scripts. *Geoderma* 338, 464–480.
* Cohn, D.A. (1996). Neural network exploration using optimal experiment design. *Neural Networks* 9, 1071–1083.
* Diggle, P. & Lophaven, S. (2006). Bayesian geostatistical design. *Scandinavian Journal of Statistics* 33, 53–64.
* Friedman, J.H. (2001). Greedy function approximation: a gradient boosting machine. *Annals of Statistics* 29, 1189–1232.
* Gilmour, A.R., Cullis, B.R. & Verbyla, A.P. (1997). Accounting for natural and extraneous variation in the analysis of field experiments. *JABES* 2, 269–293.
* Gneiting, T. & Raftery, A.E. (2007). Strictly proper scoring rules, prediction, and estimation. *JASA* 102, 359–378.
* Gramacy, R.B. (2020). *Surrogates: Gaussian Process Modeling, Design and Optimization for the Applied Sciences*. CRC Press.
* Johnson, M.E., Moore, L.M. & Ylvisaker, D. (1990). Minimax and maximin distance designs. *Journal of Statistical Planning and Inference* 26, 131–148.
* Krause, A., Singh, A. & Guestrin, C. (2008). Near-optimal sensor placements in Gaussian processes. *JMLR* 9, 235–284.
* MacKay, D.J.C. (1992). Information-based objective functions for active data selection. *Neural Computation* 4, 590–604.
* McKay, M.D., Beckman, R.J. & Conover, W.J. (1979). A comparison of three methods for selecting values of input variables in the analysis of output from a computer code. *Technometrics* 21, 239–245.
* Morris, T.P., White, I.R. & Crowther, M.J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38, 2074–2102.
* Settles, B. (2009). *Active Learning Literature Survey*. Computer Sciences Technical Report 1648, University of Wisconsin–Madison.
* Zhu, Z. & Stein, M.L. (2006). Spatial sampling design for prediction with estimated parameters. *JABES* 11, 24–44.
