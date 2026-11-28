# Does active learning pay for soil sampling? A reproducible Monte Carlo comparison of adaptive and space-filling designs for fertility mapping and field-trial blocking

*Draft manuscript — AgriSoilActive v0.1.0. All numbers in this draft are produced by
`scripts/run_benchmark.py` and `scripts/make_figures.py` in this repository; nothing has
been typed in by hand. Tables referenced here live in `reports/tables/`.*

## Abstract

Soil-fertility maps for field experiments must be built from few laboratory samples. We
compared five static designs (simple random, systematic, stratified, maximin, Latin
hypercube) with sequential active learning (max-variance, IMSE, mutual information,
hybrid uncertainty + distance, query-by-committee) under kriging, P-spline, random-forest
and gradient-boosting surrogates, on 200 simulated 200-plot fields for each of three
field types (linear gradient, hotspots, anisotropic Matérn), at budgets of 20, 35 and 50
samples, using common random numbers. IMSE active learning with ordinary kriging reduced
RMSE relative to a maximin design only at the smallest budget (hotspot −6.5%, anisotropic
−4.3%); at 50 samples all kriging-based active rules were within ±0.013 RMSE units of
maximin. Max-variance sampling and tree-ensemble committees were consistently worse, and
universal kriging helped on the gradient field. Plug-in REML kriging intervals under-covered
(79–86% for nominal 95%), largely because space-filling and active designs, which lack close
sample pairs, let REML collapse the nugget to zero in 43–47% of fits; a follow-up showed
that devoting 20% of the budget to close pairs raised coverage by 4–7 points on the
patchy fields, at an RMSE cost of up to 6%. Blocking a
4-treatment trial on a maximin, systematic or active-learning kriging map raised relative efficiency over a completely
randomised design to 2.9–4.2 (oracle 4.9–5.0), well above conventional geometric blocking
(2.2–3.6). Follow-ups showed that kriging with
estimated anisotropy reduces RMSE by 5–11% on a directional field but overfits elsewhere
(+18% at 20 samples on the hotspot field), and that on a 4× larger field with the same budget
fractions the active-learning gain shrinks to about 2% at most, i.e. it is a small-absolute-sample effect.
A well-spread design with kriging captures nearly all of the benefit of active learning
except when only about 20 samples can be afforded.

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

All 30,600 method × budget × replicate evaluations completed; no surrogate fit raised an
error (Table S-diagnostics in `reports/tables/tables.md`). Unless stated otherwise, values
are means (MCSE) over $M=200$ replicates, and differences are CRN-paired against
*Maximin + OK*.

### 3.1 Map accuracy

**Budget dependence of active learning (Fig. 1).** At $B=20$ (10 pilot + 10 adaptive
samples), IMSE active learning with OK reduced RMSE by 0.068 (0.017) on the hotspot field
(1.050 → 0.982) and by 0.031 (0.011) on the anisotropic field (0.716 → 0.686); on the
linear-gradient field the difference was −0.005 (0.007). Mutual information behaved
similarly (−0.054 (0.016) and −0.019 (0.011)), and batch IMSE with $q=5$ lost almost
nothing relative to one-at-a-time IMSE. By $B=35$ only the anisotropic advantage remained
(−0.015 (0.007)); by $B=50$ every kriging-based active rule lay within ±0.013 of maximin
(e.g. hotspot IMSE +0.013 (0.006), anisotropic −0.001 (0.005)).

**Static designs.** Systematic and maximin designs were statistically indistinguishable at
$B=50$ (differences ≤ 0.008), and systematic sampling was the best single method on the
hotspot field at $B=20$ (−0.085 (0.017) versus maximin). Stratified sampling was slightly
worse (+0.012 to +0.027), Latin hypercube and SRS clearly worse (+0.046 to +0.088 at $B=50$).

**Acquisition rules.** Pure max-variance (ALM) was the weakest kriging rule: +0.039 (0.016)
on the hotspot field at $B=20$ and +0.020 (0.006) on the gradient field at $B=50$, consistent
with its tendency to sample the field boundary. The hybrid distance-penalised rule removed
that penalty but did not improve on IMSE.

**Surrogates (Fig. 2).** Surrogate choice mattered more than acquisition. At $B=50$,
QBC with random forests and boosting ensembles had RMSE ratios of 1.13–1.42 relative to
maximin + OK, and IMSE with P-splines 1.08–1.31. With the same maximin design, RF was
competitive only on the gradient field (ratio 1.00), where the oblique-coordinate features
capture the planar trend. Universal kriging with a linear drift reduced RMSE on the gradient
field by 0.028 (0.006) and was neutral elsewhere. Hotspot-detection F1 followed the same
ordering (`fig5_hotspot_f1`).

### 3.2 Calibration (Fig. 4)

Ordinary-kriging 95% intervals under-covered for every design: 0.79–0.86 for maximin,
systematic and all active designs at $B=50$, and 0.83–0.90 for SRS and LHS. Pooling all
budgets, kriging fits whose REML optimum lay on a parameter bound — almost always a nugget
at its lower bound — covered 0.67–0.76, against 0.83–0.89 for interior optima (MCSE ≤ 0.002).
The share of boundary fits was 25% for SRS, 29% for LHS, 33% for stratified, and 43–47% for
maximin, systematic and the active rules. The RF tree spread over-covered (0.98–0.99, very
wide intervals), whereas boosting ensembles and P-spline Bayesian intervals under-covered
(0.65–0.83). The null-calibration test (true stationary GP, known parameters) recovered
nominal coverage, confirming that the shortfall comes from parameter estimation and model
misspecification, not from the predictor.

### 3.3 Downstream trial efficiency (Fig. 6)

Blocking a 4-treatment trial on the $B=50$ kriging map raised RE over CRD to 2.93–2.98
(hotspot), 3.16–3.19 (anisotropic) and 4.02–4.17 (gradient) for maximin, systematic and
active kriging designs (SRS + OK: 2.68, 2.91, 3.99), against
2.22, 2.96 and 3.61 for conventional geometric blocks and 4.91–4.98 for blocks built from
the true field. Maps therefore recovered about half of the attainable gain on the patchy
fields and about 78% on the gradient field. Differences among the maximin, systematic and active kriging
designs were negligible (≤ 0.05; 0.15 including universal kriging on the gradient field),
whereas weaker surrogates (QBC-RF/GBM) lost 0.55–0.72 RE units on the
patchy fields — in the hotspot case falling to the level of geometric blocking.

### 3.4 Follow-up: close pairs (Figs. 9–10)

To test the explanation in §3.2 we ran a pre-planned follow-up with the same seed,
scenarios, budgets and $M=200$: maximin designs in which 10%, 20% or 30% of the budget is
placed on rook neighbours of maximin points (`maximin_pairs`). Rows shared with the main
study (SRS + OK, maximin + OK; 3,600 evaluations) were reproduced bit-for-bit. With 20%
pairs, coverage rose on the anisotropic field by 0.061 (0.012), 0.066 (0.010) and 0.044
(0.010) at $B=20,35,50$, and on the hotspot field by 0.036 (0.011), 0.048 (0.008) and 0.071
(0.011); the share of boundary fits at $B=50$ fell from 26% to 9% and from 53% to 21%. On the
linear-gradient field coverage did not change (|Δ| ≤ 0.008, MCSE ≈ 0.009) and the boundary
share was already low (16%). The cost in accuracy was nil on the anisotropic field at
$B\ge35$ (+0.005 (0.005) at $B=50$) but real on the hotspot field (+0.027 (0.006) to +0.045
(0.010) RMSE; map-guided RE −0.07 to −0.14). CRPS changed by at most 0.02. Even with pairs,
coverage peaked at about 0.90.

### 3.5 Follow-up: anisotropic kriging (Fig. 11)

Kriging with estimated geometric anisotropy (§4.1 of the specification), under a maximin
design, lowered RMSE on the anisotropic field by 0.042 (0.014), 0.035 (0.008) and 0.049
(0.006) at $B=20,35,50$ (−6% to −11%) and raised map-guided RE by 0.11–0.24. On the fields
without directional structure the two extra parameters were a liability: on the hotspot
field RMSE rose by 0.186 (0.019) at $B=20$ (+18%), 0.050 (0.012) at $B=35$ and 0.016 (0.006)
at $B=50$; on the gradient field by 0.003–0.012. Coverage fell by 0.015–0.041 on those
fields. Combined with IMSE active learning, anisotropic kriging improved on isotropic
active learning only on the anisotropic field at $B\ge35$ (−0.032 (0.008), −0.042 (0.006)) and
was no better than anisotropic kriging on a maximin design, at ≈ 3.5× the run time.

### 3.6 Follow-up: a larger field (Fig. 12)

To separate the effect of the budget *fraction* from that of the absolute sample size, we
repeated the core comparison on a 40 × 20 field ($N=800$) with the same scenario
parameters, a 5% pilot ($B_0=40$), and budgets of 10%, 17.5% and 25% ($B=80,140,200$);
active methods used $q=5$ (shown in §3.1 to match $q=1$). At $B=80$, IMSE reduced RMSE relative
to maximin by 0.017 (0.008) on the hotspot field (−2.2%, against −6.5% at the same fraction
on the 200-plot field), −0.003 (0.006) on the anisotropic and −0.012 (0.008) on the gradient
field; mutual information behaved identically. Systematic sampling matched active learning on
the hotspot (−0.026 (0.007)) and gradient (−0.024 (0.007)) fields but was worse on the
anisotropic field at $B=80$ (+0.033 (0.005)), where its axis-aligned lattice under-samples the
oblique direction. At $B=140$ and $200$ active learning was 0–0.009 better than maximin
(MCSE 0.002–0.005) and within ±0.007 of systematic sampling; SRS remained 0.036–0.100 worse
except on the gradient field at $B=80$. Active learning improved coverage at $B=80$ by
0.02–0.04 and left trial RE essentially unchanged (|Δ| ≤ 0.05). No fit failed.

### 3.7 Computation

Active kriging required ≈ 1.3 s per replicate to $B=50$ (≈ 0.03 s per acquisition step on
one CPU core) versus 0.03 s for random/systematic/stratified/LHS designs and 0.19 s for
maximin (exchange algorithm). Committee methods were slowest (1.8–3.6 s). Of 100,800
kriging refits inside active loops, 220 (0.2%) ended without L-BFGS-B convergence; of
24,000 P-spline GCV searches, 760 (3.2%) hit the Nelder–Mead iteration limit. All were
retained and flagged.

## 4. Discussion

**Why active learning gives little at moderate budgets.** For a GP surrogate with fixed
covariance parameters, posterior variance depends only on sample locations, so ALM, IMSE and
MI are deterministic space-filling rules; the data enter only through re-estimated
parameters. When those parameters are poorly identified from 10–20 samples, the adaptive rule
mostly reproduces what a maximin or systematic design achieves in one step. The advantage we
observed at $B=20$ on the hotspot and anisotropic fields is consistent with the estimated
range and anisotropy beginning to steer sampling once a few observations reveal them; it
vanished once the static design itself became dense enough.

**Calibration is a design problem.** Designs that maximise spread contain no short-distance
pairs, so the nugget is weakly identified and REML often sets it to zero, producing
over-confident intervals. This echoes design-for-estimation results (Zhu & Stein 2006;
Diggle & Lophaven 2006), which recommend adding close pairs to space-filling designs.
Our follow-up confirms the mechanism on the two fields where it applied: devoting 20% of the
budget to close pairs cut boundary-nugget fits by more than half and raised coverage by 4–7
points, at a modest accuracy cost that was largest on the hotspot field. It did not help on
the gradient field, where the shortfall comes instead from fitting a constant-mean model to
a trended surface, and it did not reach nominal coverage anywhere, so the remaining gap
reflects plug-in estimation of the range and sill and model misspecification. Where
uncertainty maps feed decisions, practitioners should reserve some samples for close pairs,
consider a trend model or a nugget prior, and not read plug-in coverage of 0.80–0.90 as 0.95.

**Map quality and trial precision.** Trial efficiency is driven by the broad fertility
structure the map captures, so all well-spread kriging maps gave similar RE; on the
gradient field even the weakest maps beat geometric blocking, but on the patchy fields poor
maps fell to, or below, the geometric-blocking level. The gap to the
oracle (≈ 1.8 RE units on patchy fields) suggests that further sampling remains worthwhile
when the planned trial is large.

**What the follow-ups add.** The larger-field study locates the advantage of active learning:
at the same budget fraction but four times as many samples, the gain largely vanished, which is
what one expects if adaptivity pays off mainly while the covariance parameters are still poorly
determined. Anisotropic kriging is a model-choice question rather than a sampling one: it pays
when the anisotropy is real and the sample is large enough to estimate it, and otherwise costs
accuracy and calibration. A likelihood-ratio or cross-validation check of isotropy before
adopting it is a natural safeguard.

**Limitations.** Results are for two field sizes (200 and 800 plots), one lab-noise level, a
fixed Matérn-3/2 working model for kriging (misspecified for the exponential hotspot and
Matérn-5/2 anisotropic fields), pilots of 5% of the field,
and a trial model in which fertility acts linearly on yield. Tree ensembles were not tuned per
scenario. Real fields add sampling logistics (travel, turnaround between rounds) that favour
static designs further. The framework makes each of these extensions a configuration change.

**Conclusion.** On fields of this size, a systematic or maximin design analysed by kriging
captures nearly all of the map accuracy and trial-design benefit that active learning offers.
IMSE- or MI-based active learning is worth considering only at very small budgets (about 10%
of plots), and maximum-variance sampling should be avoided.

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
