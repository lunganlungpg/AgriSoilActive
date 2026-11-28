# AgriSoilActive — Mathematical Specification

Version 0.1 · This document is the normative reference for the implementation.
Every formula below maps to a named function in `src/agrisoilactive/`; the
mapping is listed in §9 (validation matrix). Where the implementation makes an
approximation, it is stated explicitly here.

---

## 1. Field geometry

A rectangular field is the grid
$\mathcal{G} = \{1,\dots,R\}\times\{1,\dots,C\}$ with $N = RC$ plots.
Plot $u = (i, j)$ (row $i$, column $j$) has centroid

$$
\mathbf{s}_u = (x_j, y_i)^\top = \big((j-1)\,\Delta_x,\;(i-1)\,\Delta_y\big)^\top .
$$

Plots are enumerated in row-major order, $u = (i-1)C + (j-1) \in \{0,\dots,N-1\}$
(`FieldGrid.coords`). Distances are Euclidean unless anisotropy is specified.

## 2. Latent field and observation model

$$
Z(\mathbf{s}_u) = \mu + f(\mathbf{s}_u) + \eta(\mathbf{s}_u),\qquad
y_u = Z(\mathbf{s}_u) + \epsilon_u,\quad \epsilon_u \overset{iid}{\sim} \mathcal{N}(0,\sigma^2_{\text{lab}}).
$$

* $\mu$ — field mean (e.g. 25 mg kg⁻¹ Olsen-P).
* $f$ — deterministic trend (§2.1).
* $\eta \sim \mathcal{N}(\mathbf{0}, \boldsymbol\Sigma)$ — zero-mean spatial process (§3).
* $\epsilon$ — laboratory / sub-sampling error, independent of $\eta$.

**Prediction target.** All accuracy and calibration metrics target the
*latent* surface $Z$ at every plot of $\mathcal{G}$, not the noisy $y$.
Hence predictive standard deviations reported by surrogates are for $Z$
(no $\sigma^2_{\text{lab}}$ term) unless `include_noise=True`.

**Common random numbers.** For one Monte Carlo replicate, one vector
$\boldsymbol\epsilon \in \mathbb{R}^N$ is drawn once; sampling plot $u$ reveals
$y_u = Z_u + \epsilon_u$. Because every design samples a plot at most once,
this is distributionally identical to drawing noise at sampling time, while
guaranteeing that two designs which sample the same plot see the same
measurement (CRN).

### 2.1 Deterministic trends $f$

Let $\tilde x = x/x_{\max}$, $\tilde y = y/y_{\max}\in[0,1]$.

| Name | Formula |
|---|---|
| homogeneous | $f \equiv 0$ |
| linear | $f = a\,(\tilde x - \tfrac12)\cos\phi + a\,(\tilde y - \tfrac12)\sin\phi$ |
| quadratic | $f = a\,[(\tilde x - c_x)^2 + (\tilde y - c_y)^2] - \bar f$ |
| striping | $f = a_r \sin(2\pi i / p_r) + a_c \sin(2\pi j / p_c)$ |
| hotspots | $f = \sum_k h_k \exp\!\big(-\lVert \mathbf{s} - \mathbf{c}_k\rVert^2 / (2 w_k^2)\big)$ |

Trends are additive: a scenario may combine several (`CompositeTrend`). The
quadratic trend is centred ($\bar f$ = its grid mean) so that $\mu$ stays the
field mean.

## 3. Covariance models

$\boldsymbol\Sigma_{uv} = \sigma(\mathbf{s}_u)\,\sigma(\mathbf{s}_v)\,\rho(\mathbf{s}_u,\mathbf{s}_v) + \tau^2_{\text{guard}}\,\delta_{uv}$.

### 3.1 Stationary isotropic correlations, $h = \lVert \mathbf{s}-\mathbf{s}'\rVert/\ell$

| Model | $\rho(h)$ |
|---|---|
| Exponential (= Matérn ν=½) | $e^{-h}$ |
| Matérn ν=3/2 | $(1+\sqrt3 h)\,e^{-\sqrt3 h}$ |
| Matérn ν=5/2 | $(1+\sqrt5 h + \tfrac53 h^2)\,e^{-\sqrt5 h}$ |
| Matérn general ν | $\frac{2^{1-\nu}}{\Gamma(\nu)}(\sqrt{2\nu}h)^\nu K_\nu(\sqrt{2\nu}h)$ |
| Gaussian | $e^{-h^2/2}$ |

All are positive definite in $\mathbb{R}^d$ for every $d$ (Bochner; Stein 1999),
so $\boldsymbol\Sigma$ is strictly PD for distinct locations in exact
arithmetic. In floating point the Gaussian kernel (and Matérn 5/2 at long
ranges) is numerically singular; the **nugget guard**
$\tau^2_{\text{guard}} = \max(\tau^2_{\text{user}},\,10^{-8}\sigma^2)$ is
added for the Gaussian model and is user-configurable for all models.

### 3.2 Geometric anisotropy

With major-axis angle $\theta$ and ratio $r = \ell_{\min}/\ell_{\max} \in (0,1]$,

$$
h = \big\lVert \operatorname{diag}(1, 1/r)\,\mathbf{R}(-\theta)\,(\mathbf{s}-\mathbf{s}')\big\rVert / \ell ,
$$

i.e. correlation decays $1/r$ times faster along the minor axis. Linear
transformation of the coordinates preserves positive definiteness.

### 3.3 Nonstationarity

* **Variance regime:** $\sigma(\mathbf{s}) = \sigma_0\,\exp\{\beta_\sigma(\tilde x - \tfrac12)\}$.
  $\mathbf{D}\mathbf{P}\mathbf{D}$ with diagonal $\mathbf{D}\succ0$ and PD
  correlation $\mathbf{P}$ is PD.
* **Range regime** (Paciorek & Schervish 2006, isotropic local ranges
  $\ell(\mathbf{s}) = \ell_0\exp\{\beta_\ell(\tilde x - \tfrac12)\}$, $d=2$):
  $$
  \rho(\mathbf{s},\mathbf{s}') = \frac{2\,\ell\,\ell'}{\ell^2+\ell'^2}\;
  \rho_0\!\left(\frac{\sqrt2\,\lVert\mathbf{s}-\mathbf{s}'\rVert}{\sqrt{\ell^2+\ell'^2}}\right),
  $$
  which is PD for any $\rho_0$ that is PD in all dimensions (all models in §3.1).

### 3.4 Validation

`validate_covariance(K)` checks
1. finiteness;
2. symmetry: $\max|K - K^\top| \le 10^{-10}\max|K|$;
3. strict PD: Cholesky $K = LL^\top$ succeeds **and**
   $\min_u L_{uu}^2 > 10^{-14}\max_u K_{uu}$.

Failure raises `CovarianceError`; nothing is silently regularised. The
Cholesky factor is returned and used to simulate $\eta = L\mathbf{z}$,
$\mathbf{z}\sim\mathcal{N}(0,I_N)$.

## 4. Surrogate models

Interface: `fit(S, y) -> self`, `predict(S, return_std) -> (mean, std)`.
Every fit writes a `FitInfo(converged, message, n_failed_starts, ...)`; a
non-converged optimiser is **recorded**, never dropped.

### 4.1 Ordinary / Universal Kriging (Gaussian process)

Model $y = F\boldsymbol\beta + \eta + \epsilon$, $F$ = mean basis:
OK $F=\mathbf 1$; UK $F=[\mathbf 1, x, y]$ (linear drift) or with
$x^2, xy, y^2$ (quadratic drift). Parameterise
$\operatorname{Cov}(y) = \sigma^2(\mathbf{R}_\ell + g I) \equiv \sigma^2 \mathbf{V}$, $g = \tau^2/\sigma^2$.

**Profiled likelihoods.** With $\hat{\boldsymbol\beta} = (F^\top V^{-1}F)^{-1}F^\top V^{-1}y$, $r = y - F\hat\beta$, $p = \operatorname{rank} F$:

$$
\ell_{\text{ML}}(\ell,g) = -\tfrac12\big[n\log\hat\sigma^2_{\text{ML}} + \log|V|\big],\quad \hat\sigma^2_{\text{ML}} = r^\top V^{-1}r/n
$$
$$
\ell_{\text{REML}}(\ell,g) = -\tfrac12\big[(n-p)\log\hat\sigma^2_{\text{R}} + \log|V| + \log|F^\top V^{-1}F|\big],\quad \hat\sigma^2_{\text{R}} = r^\top V^{-1}r/(n-p)
$$

(constants dropped). Maximised over $(\log\ell, \log g)$ in a box by
L-BFGS-B with multi-start (one start = previous optimum when refitting in the
active loop). Default is REML.

**Predictor** at $\mathbf{s}_*$ with $k_* = \sigma^2 \mathbf{r}_*$, $K = \sigma^2V$, $A = F^\top K^{-1}F$, $\mathbf u_* = f_* - F^\top K^{-1}k_*$:

$$
\hat Z(\mathbf{s}_*) = f_*^\top\hat\beta + k_*^\top K^{-1}(y - F\hat\beta)
$$
$$
\operatorname{Cov}(Z_a, Z_b\mid y) = k(a,b) - k_a^\top K^{-1}k_b + \mathbf u_a^\top A^{-1}\mathbf u_b
$$

(Universal-kriging variance; the last term accounts for estimating $\beta$.)
Hyperparameters are plugged in (no inflation for their uncertainty — expect
mild under-coverage at small $n$; this is measured, not hidden).

**Exact interpolation.** If $g = 0$ is fixed, $\hat Z(\mathbf{s}_u) = y_u$ and
$\operatorname{Var}=0$ at observed sites (up to the numerical jitter
$10^{-10}$, test tolerance $10^{-6}$).

**Geometric anisotropy (optional, `ok_aniso` / `uk_aniso`).** The correlation is
evaluated on transformed coordinates $T_{\theta,r}\mathbf{s}$ of §3.2, so
$\rho(\mathbf{s},\mathbf{s}') = \rho_0(\lVert T_{\theta,r}(\mathbf{s}-\mathbf{s}')\rVert/\ell)$
with $\ell$ the major-axis range. $(\theta, \log r)$ are appended to the REML
parameter vector with bounds $\theta\in[0,\pi]$, $r\in[0.1, 1]$; because the
angle surface is multimodal, the optimiser starts from $\theta\in\{0, \pi/3, 2\pi/3\}$
(plus warm and random starts). The boundary diagnostic `at_bound` is computed on
$(\ell, g)$ only, as $\theta$ is periodic and $r=1$ is the isotropic model. A linear
coordinate map leaves the constant and linear drift spaces unchanged, so the
anisotropic predictor equals the isotropic predictor on $T_{\theta,r}\mathbf{s}$ (tested).

### 4.2 2D tensor-product P-spline

Cubic B-spline bases $B_x$ ($k_x$ functions) and $B_y$ ($k_y$) on equally
spaced knots spanning the field; row-wise Kronecker product
$\mathbf{B} = B_x \,\square\, B_y\in\mathbb{R}^{n\times k_xk_y}$. Penalty
(Eilers & Marx 2003):

$$
\mathbf{P}(\lambda_x,\lambda_y) = \lambda_x\,D_x^\top D_x\otimes I_{k_y} + \lambda_y\,I_{k_x}\otimes D_y^\top D_y + 10^{-8}I ,
$$

$D$ = second-order difference matrices. $\hat\alpha = (B^\top B + P)^{-1}B^\top y$.
Smoothing parameters minimise GCV
$= n\,\text{RSS}/(n - \text{edf})^2$, $\text{edf} = \operatorname{tr}\,H$, over a
$\log_{10}\lambda$ grid followed by Nelder–Mead refinement. Bayesian posterior
(Wahba 1983; Wood 2017 §6.10):
$\operatorname{Cov}(\alpha\mid y) = \hat\sigma^2 (B^\top B + P)^{-1}$,
$\hat\sigma^2 = \text{RSS}/(n-\text{edf})$, so
$\operatorname{Cov}(Z_a,Z_b\mid y) = \mathbf b_a^\top\operatorname{Cov}(\alpha\mid y)\mathbf b_b$
and noise variance $\hat\tau^2=\hat\sigma^2$.

### 4.3 Random Forest and Gradient Boosting

Feature map $\phi(\mathbf{s})$:
1. scaled coordinates $(\tilde x,\tilde y)$;
2. oblique coordinates $\tilde x\cos\alpha_m + \tilde y\sin\alpha_m$ for
   $\alpha_m = m\pi/6$, $m=1,\dots,5$ (Møller et al. 2020);
3. neighbour features: inverse-distance-weighted mean of the $k=4$ nearest
   **other** observations and distance to the nearest other observation.
   For training rows the point itself is excluded (leave-one-out), avoiding
   target leakage (Hengl et al. 2018 use buffer distances; we use the
   compact kNN variant).

*RF*: `RandomForestRegressor`. Predictive variance = variance of the
$T$ tree predictions (spec-mandated; known to under-estimate total
predictive error — measured by coverage).

*GBM*: ensemble of $E$ `GradientBoostingRegressor` members trained on
bootstrap resamples with distinct seeds; mean and variance across members
(mode `"ensemble"`, default). Mode `"quantile"` fits $q_{0.025}, q_{0.5},
q_{0.975}$ quantile-loss models with
$\hat\sigma = (q_{0.975}-q_{0.025})/(2\times1.95996)$.

*Ensemble covariance* (used only for IMSE/MI with tree surrogates — a
heuristic, documented as such): $\widehat{\operatorname{Cov}}(Z_a,Z_b) =$
sample covariance of member predictions at $a$ and $b$; noise variance
$\hat\tau^2$ = OOB (RF) or out-of-bag-member (GBM) residual variance.

## 5. Sampling designs

Budget $B$, unique plot indices, $|\mathcal{S}| = B$ exactly.

| Design | Definition |
|---|---|
| SRS | uniform random $B$-subset without replacement |
| Systematic | lattice $n_r\times n_c$, $n_rn_c\ge B$ chosen with $n_r/n_c\approx R/C$, common random start offset; if $n_rn_c > B$, lattice points are dropped uniformly at random |
| Stratified | $\mathcal{G}$ split into $B$ near-equal contiguous rectangles (rows × columns of strata, remainders absorbed); one plot drawn uniformly from each |
| Maximin | greedy farthest-point from a random start, then pairwise exchange maximising the minimum inter-point distance (ties broken by the sum of nearest-neighbour distances) |
| LHS | continuous Latin hypercube in $[0,1]^2$ snapped to the nearest unused plot centroid |

## 6. Active learning

Pilot $\mathcal D_0$ of size $B_0$ (default maximin), then repeat until
$|\mathcal{D}| = B$: fit surrogate; choose a batch of
$q_t = \min(q, B - |\mathcal{D}|)$ candidates from $\mathcal{U}$ (unsampled plots);
reveal their $y$. Hyper-parameters are re-estimated each step. Let
$C(\cdot,\cdot)$ denote the current posterior covariance of $Z$ and
$\tau^2$ the surrogate's noise variance.

1. **ALM / max variance** (MacKay 1992): $\arg\max_{c\in\mathcal U} C(c,c)$.
2. **IMSE / ALC** (Cohn 1996): conditioning on a noisy observation at $c$ gives
   $\sum_{g\in\mathcal G}\operatorname{Var}(Z_g\mid\mathcal D\cup c) = \sum_g C(g,g) - \Delta(c)$,
   $$\Delta(c) = \frac{\sum_{g\in\mathcal G} C(g,c)^2}{C(c,c)+\tau^2},$$
   so $\arg\min_c \text{IMSE}(c) = \arg\max_c \Delta(c)$. Since $\Delta\ge0$,
   IMSE is monotonically non-increasing in added points (tested).
3. **Mutual information** (Krause, Singh & Guestrin 2008): with
   $\Sigma_{\mathcal U} = C_{\mathcal U\mathcal U} + \tau^2 I$,
   $$\delta_{\text{MI}}(c) = \frac{C(c,c)+\tau^2}{\operatorname{Var}(y_c\mid y_{\mathcal U\setminus c})} = (C(c,c)+\tau^2)\,[\Sigma_{\mathcal U}^{-1}]_{cc},$$
   maximised (equivalently, max $H(y_c\mid\mathcal D) - H(y_c\mid\mathcal D, y_{\mathcal U\setminus c})$).
   *Note:* the single-point entropy reduction $\tfrac12\log(1 + C(c,c)/\tau^2)$
   is monotone in $C(c,c)$ and hence identical to ALM; MI differs by
   discounting points that are well-predicted by the remaining unsampled
   region, which pushes samples away from the boundary.
4. **Query-by-committee** (Seung et al. 1992): disagreement
   $= \frac1{E-1}\sum_e (\hat Z_e(c) - \bar Z(c))^2$ over committee members
   (trees, boosting members, or — for GP/P-spline — $E$ posterior draws).
5. **Hybrid** uncertainty + space filling:
   $a(c) = (1-w)\,\frac{C(c,c)}{\max_{\mathcal U}C} + w\,\frac{d(c,\mathcal D)}{\max_{\mathcal U}d}$,
   $d$ = Euclidean distance to the nearest sampled plot, $w\in[0,1]$ (default 0.5).

**Batch-$q$.** Selection is greedy-sequential. For criteria 1–3 and 5 with a
covariance-capable surrogate the posterior is conditioned exactly after each
pick (variance does not depend on the unseen $y$):
$C \leftarrow C - C_{\cdot c}C_{c\cdot}/(C_{cc}+\tau^2)$. For QBC (and
ALM without covariance), each pick excludes candidates within the
minimum separation $r_{\min}$ = (field diagonal)$/\sqrt{2(n_t+q)}$ of the batch ($n_t$ = current sample size)
(local penalisation); if no candidate remains the exclusion is dropped.

**Constraints (tested).** $\mathcal D$ never contains duplicates; the loop
stops at exactly $B$; failures of a surrogate fit at step $t$ are logged
and the batch is chosen by maximin fallback, flagged `fallback=True`.

## 7. Evaluation metrics

On the full grid with $Z_u$ the truth, $\hat Z_u$, $\hat\sigma_u$:

* RMSE $=\sqrt{\frac1N\sum(\hat Z_u - Z_u)^2}$, MAE, bias $=\frac1N\sum(\hat Z_u - Z_u)$,
* $R^2 = 1 - \sum(\hat Z - Z)^2/\sum(Z - \bar Z)^2$,
* hotspot F1: $H = \{u: Z_u \ge Q_{0.9}(Z)\}$, $\hat H = \{u: \hat Z_u \ge Q_{0.9}(\hat Z)\}$; F1 $= 2|H\cap\hat H|/(|H|+|\hat H|)$,
* coverage of the 95% interval $\hat Z_u\pm1.95996\hat\sigma_u$, mean width $2\times1.95996\,\overline{\hat\sigma}$,
* Gaussian CRPS (Gneiting & Raftery 2007), $z = (Z-\hat Z)/\hat\sigma$:
  $\text{CRPS} = \hat\sigma\big[z(2\Phi(z)-1) + 2\varphi(z) - 1/\sqrt\pi\big]$;
  for $\hat\sigma = 0$, CRPS $=|Z - \hat Z|$. Averaged over plots.

### 7.1 Downstream experimental utility

A $v$-treatment trial occupies all $N$ plots ($N$ divisible by $v$):
$$
Y_u = \alpha + \tau_{t(u)} + \gamma\,(Z_u - \bar Z) + e_u,\quad e_u\sim\mathcal N(0,\sigma^2_e).
$$
Three analyses per randomisation:
* **CRD** (no map): one-way ANOVA; residual MS $s^2_0$.
* **ANCOVA**: treatment + covariate $\hat Z$; residual MS $s^2_{\text{cov}}$.
* **RCBD by map**: plots ranked by $\hat Z$ and cut into $N/v$ blocks of $v$
  consecutive ranks; treatments randomised within blocks; residual MS $s^2_{\text{blk}}$.
Relative efficiency $\text{RE} = s^2_0 / s^2_{\cdot}$ (Cochran & Cox 1957,
without degrees-of-freedom correction; df-corrected RE also reported).
The same quantities with the true $Z$ give the *oracle* RE, and
$\text{gain recovered} = (\text{RE}-1)/(\text{RE}_{\text{oracle}}-1)$.
Each replicate averages $n_{\text{rand}}$ randomisations (default 20).

### 7.2 Monte Carlo standard errors

For replicate values $\theta_1,\dots,\theta_M$ (failures excluded **and
counted**, $M' \le M$ valid):
$\bar\theta$, $\text{MCSE} = s_\theta/\sqrt{M'}$ (Morris, White & Crowther 2019).
Coverage is a mean of per-replicate proportions, same formula.
Paired difference between methods A, B under CRN:
$\text{MCSE}(\bar\theta_A - \bar\theta_B) = s_{A-B}/\sqrt{M'}$.
Ratio of means $\bar a/\bar b$ (delta method):
$\text{MCSE} \approx \frac{\bar a}{\bar b}\sqrt{\frac{s_a^2}{M'\bar a^2} + \frac{s_b^2}{M'\bar b^2} - \frac{2 s_{ab}}{M'\bar a\bar b}}$.

## 8. Reproducibility

Each random stream is a `numpy.random.SeedSequence` built from integer
tuples only (never from iteration order):

| Stream | Entropy |
|---|---|
| field + noise | `(seed, rep, crc32(scenario))` |
| pilot design | `(seed, rep, crc32(scenario), crc32("pilot"))` |
| method | `(seed, rep, crc32(scenario), crc32(method), B)` |
| downstream trial | `(seed, rep, crc32(scenario), crc32("trial"))` |

Therefore results are identical for any `n_jobs` and any ordering of tasks
(tested). CRN: all methods in a replicate see the same field, noise, pilot
and trial randomisations.

## 9. Validation matrix

| # | Property | Test |
|---|---|---|
| V1 | Σ symmetric & Cholesky-PD for every kernel/anisotropy/nonstationary option | `test_field.py::test_covariance_pd_all_models` |
| V2 | Closed-form Matérn ν∈{½,3/2,5/2} equals Bessel form | `test_field.py::test_matern_closed_form_matches_bessel` |
| V3 | Non-PD input rejected | `test_field.py::test_validate_rejects_non_pd` |
| V4 | Simulated η empirical covariance ≈ Σ | `test_field.py::test_simulation_moments` |
| V5 | Designs: exact size, unique, in range, exclusion respected | `test_field.py::test_designs_*` |
| V6 | Kriging interpolates exactly when τ²=0 | `test_surrogates.py::test_kriging_exact_interpolation` |
| V7 | Kriging posterior equals hand-computed 1D/2D solution | `test_surrogates.py::test_kriging_analytic_*` |
| V8 | All surrogates return finite mean, positive std | `test_surrogates.py::test_all_surrogates_finite` |
| V9 | IMSE non-increasing as points added; Δ(c) ≥ 0 | `test_acquisition.py::test_imse_monotone` |
| V10 | No duplicates; |D| = B exactly for all q | `test_acquisition.py::test_loop_budget_*` |
| V11 | Batch conditioning equals refit with fixed hyper-parameters | `test_acquisition.py::test_batch_conditioning_exact` |
| V12 | CRPS closed form = numerical integral | `test_metrics.py::test_crps_numeric` |
| V13 | MCSE formulas match bootstrap | `test_metrics.py::test_mcse_*` |
| V14 | n_jobs=1 and n_jobs=2 give identical results | `test_benchmark.py::test_parallel_reproducible` |
| V15 | 95% PI coverage ≈ 0.95 under a true GP (known & estimated θ) | `test_benchmark.py::test_null_calibration` |
| V16 | Oracle RE ≥ 1 in expectation; RE with true map = oracle | `test_metrics.py::test_downstream_*` |
| V17 | Anisotropic kriging = isotropic kriging on transformed coordinates; ratio 1 = isotropic | `test_surrogates.py::test_aniso_*` |
| V18 | REML recovers anisotropy angle and ratio of a simulated field | `test_surrogates.py::test_aniso_kriging_recovers_direction_and_ratio` |
| V19 | Close-pairs design: exact size, contains pairs, reduces to maximin when `pair_fraction = 0` | `test_field.py::test_maximin_pairs_contains_close_pairs` |

## References

* Cochran, W.G. & Cox, G.M. (1957). *Experimental Designs*, 2nd ed. Wiley.
* Cohn, D.A. (1996). Neural network exploration using optimal experiment design. *Neural Networks* 9, 1071–1083.
* Eilers, P.H.C. & Marx, B.D. (2003). Multivariate calibration with temperature interaction using two-dimensional penalized signal regression. *Chemometrics and Intelligent Laboratory Systems* 66, 159–174.
* Gneiting, T. & Raftery, A.E. (2007). Strictly proper scoring rules, prediction, and estimation. *JASA* 102, 359–378.
* Hengl, T., Nussbaum, M., Wright, M.N., Heuvelink, G.B.M. & Gräler, B. (2018). Random forest as a generic framework for predictive modeling of spatial and spatio-temporal variables. *PeerJ* 6, e5518.
* Krause, A., Singh, A. & Guestrin, C. (2008). Near-optimal sensor placements in Gaussian processes. *JMLR* 9, 235–284.
* MacKay, D.J.C. (1992). Information-based objective functions for active data selection. *Neural Computation* 4, 590–604.
* Møller, A.B., Beucher, A.M., Pouladi, N. & Greve, M.H. (2020). Oblique geographic coordinates as covariates for digital soil mapping. *SOIL* 6, 269–289.
* Morris, T.P., White, I.R. & Crowther, M.J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38, 2074–2102.
* Paciorek, C.J. & Schervish, M.J. (2006). Spatial modelling using a new class of nonstationary covariance functions. *Environmetrics* 17, 483–506.
* Seung, H.S., Opper, M. & Sompolinsky, H. (1992). Query by committee. *Proc. COLT*, 287–294.
* Stein, M.L. (1999). *Interpolation of Spatial Data*. Springer.
* Wahba, G. (1983). Bayesian "confidence intervals" for the cross-validated smoothing spline. *JRSS B* 45, 133–150.
* Wood, S.N. (2017). *Generalized Additive Models*, 2nd ed. CRC Press.
