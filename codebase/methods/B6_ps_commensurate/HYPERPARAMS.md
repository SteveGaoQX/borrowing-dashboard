# B6 — PS-adjusted commensurate prior: hyperparameters

Sources: Hobbs, Sargent & Carlin (2012), Bayesian Anal 7(3):639–674 (PMC4007051); Lin, Gamalo-Siebers & Tiwari (2018),
Pharm Stat 17:629–647 (matching only, no commensurate prior); psBayesborrow 1.1.0, psborrow2 0.0.5.1; runs/1–7. On the
platform both routes use the τ-integrated engine (`code/ps_commensurate_logit.stan`), so the τ prior is Gamma(0.5, b)
on the precision = Cauchy(0, √(2b)) on the baseline gap.

## Weighted route

- **τ prior: (b), and (a) through how much is borrowed when the data agree.** Hobbs et al. give Gamma(cτ̃, c) (Eq. 7)
  and a spike-and-slab (Eq. 8) and prefer the latter; the Gamma "is most biased" (Tables 2–3). psborrow2's examples
  use Gamma(0.001, 0.001). On the runs/4 replicates: Gamma(0.5, 2), (0.5, 0.125), (0.001, 0.001) give power 0.524,
  0.566, 0.586 without drift and worst type I 0.042, 0.046, 0.054 (runs/7). Tune b ∈ {0.02, 0.125, 0.5, 2} (gap scale
  0.2–2); shape 0.5.
- **Weight scale: (a), but small effect.** Vignette: divided by the maximum (sum 113.6 on runs/6); PS_SAM: Kish n*
  (265.9). The log-OR posterior was the same (0.371 vs 0.371), because the precision reaching the current intercept is
  1/(1/τ + 1/I_ext) and 1/τ dominates (runs/7). Fix Kish n*.
- **PS model, trimming: modelling choice.** Logistic, main effects; the same trimming as PS_SAM ([0.01, 0.99], B4
  runs/7); not studied separately here.

## Matched route

- **n.EC: (a).** Lin et al. bring in N_E − N_C external controls, "the number of controls that we need ... to meet the
  desired 1:1 randomization" (Sec. 2.2, p. 632); the package examples do the same. Fix at that.
- **method.psest, method.pslink:** logistic, "a simple linear form with no interaction terms" (Sec. 3.1, p. 635). Fix
  glm / logit.
- **method.whomatch, method.matching, method.psorder:** Lin et al.'s Scheme 1 is optimal 1:1 matching of the treated,
  then N_CH kept at random; Scheme 2 nearest neighbour with an adjusted caliper (pp. 632–633). Scheme 1 =
  conc.treat + optimal, as the package examples and runs/1–4. Fix those, psorder NULL.
- **τ prior form and scale: (b).** Package: half-normal or half-Cauchy on the SD; examples normal 0.5, cauchy 2.
  runs/4: half-normal(0.5) type I 0.060 under adverse drift (noborrow 0.044), half-Cauchy(2) 0.042; both diverge,
  scales below about 0.5 cannot be sampled (runs/3). On the platform: the Gamma(0.5, b) above.

## Survival

- τ prior as above.
- psBayesborrow Weibull PH: flat priors on θ, intercepts, β and one shared shape (`stan/T2E*.stan`); nothing to set.
- psborrow2 Weibull PH: `shape_prior` (vignette exponential(1)), `baseline_prior` normal(0, 1000); vague, fixed.
- psborrow2 piecewise exponential: `cut_points`, a modelling choice; the manual asks for "an equal number of events
  within each interval". Fix in advance.

**Conclusion:** tune b of the Gamma(0.5, b) τ prior only, in both routes; fix Kish weights, n.EC = N_E − N_C,
conc.treat + optimal, logistic PS.

## Reference

Chosen implementation on this Mac: psBayesborrow 1.1.0 (`psmatch()` then `commensurate.bin/.cont/.t2e()`).
psborrow2 0.0.5.1 needs CmdStan: it runs on Rockfish, on Cannon and in a Linux container (CmdStan 2.36.0,
runs/1, 5, 6); its knobs are listed after psBayesborrow's.

## What the validation runs say about the settings (runs/1–6, 2026-11-23)

| setting | finding | run | recommendation |
|---|---|---|---|
| half-normal `scale` small (τ → 0, strong borrowing) | 7–31 % divergent draws at scales 0.001–0.1; continuous 3.7 MC SE from fullborrow on one seed, 1.19 over 10 seeds (rstan's MC SE 2.7 × too small) | runs/3, runs/7 | not for strong-borrowing settings; the τ-integrated prototype (`code/`) had no divergences |
| half-normal(0.5) (package example) | 5.6–7.8 % divergent draws per fit; type I error 0.060 when the external controls have lower response (driftOR 1/1.5), against 0.044 for noborrow | runs/4 | not robust to adverse drift; report divergences if used |
| half-Cauchy(2) (package example) | 2.2–3.4 % divergent draws; type I error 0.042 under the same drift; power 0.554 vs 0.510 for noborrow without drift | runs/4 | the safer of the two package examples |
| `chains` / `iter` | 4 × 2000 enough for R-hat and ESS at moderate scales; divergences do not go away with longer chains (they come from the centred parametrisation) and they make the Monte Carlo SE optimistic (runs/1, binary: two seed sets 2.4 MCSE apart) | runs/1, 4 | at least 4 × 2000; always report divergent transitions and R-hat from `stan.obj` |
| PS route | matching (psBayesborrow, 50 of 300 kept) and weighting (psborrow2, all 300 with PS/(1−PS) weights) use the external data differently: binary fullborrow log-OR 0.643 matched vs 0.433 weighted on the same data. | runs/2, 6 | a design choice, not a tuning parameter: state which one and why |
| psborrow2 `tau_prior` Gamma(0.001, 0.001) (vignette) | not neutral: with agreeing data the posterior precision is large (median 28–38, strong borrowing) and there are 1.5–2.9 % divergent draws; with conflicting data (runs/5) it gives little borrowing and no divergences | runs/5, 6 | prefer a prior with a stated meaning, e.g. Gamma(0.5, b) = σ with density ∝ σ⁻² exp(−b/σ²), mode √b (b = 0.125: mode 0.35) |

## psBayesborrow

| hyperparameter | function | meaning | default | how to choose | when to change |
|---|---|---|---|---|---|
| PS formula | `psmatch(formula = study ~ …)` | covariates in the trial-membership model | — (required) | prognostic covariates and confounders of source membership | always study-specific |
| `n.EC` | `psmatch` | number of external controls kept | — (required) | design: how many external controls to add (e.g. to reach the target control-arm size); must be < pool size | when the pool or the target changes |
| `method.psest`, `method.pslink` | `psmatch` | PS model: glm / gam / gbm / lasso / rpart; link | `"glm"`, `"logit"` | glm unless overlap diagnostics are poor | nonlinear selection |
| `method.whomatch` | `psmatch` | who is matched to the external pool: `conc.contl`, `conc.treat`, `conc.all`, `treat2contl` | — (required) | `conc.treat` (package examples) makes external controls resemble the treated; `conc.contl` resembles concurrent controls | estimand choice (ATT-like vs control-like) |
| `method.matching` | `psmatch` | optimal / nearest / med.* / km.* / cm.* / boot.* | — (required) | optimal (needs optmatch) | large pools (nearest is faster) |
| `method.psorder` | `psmatch` | order for nearest matching | — | `NULL` for optimal | required for nearest |
| `n.boot` | `psmatch` | bootstrap samples for boot.* matching | 100 | — | boot.* only |
| outcome formula | `commensurate.*` | covariates in the outcome model (β shared across sources) | — | same covariates as the PS model, or a prognostic subset | — |
| `method.borrow` | `commensurate.*` | list of priors: `noborrow`, `fullborrow`, `normal` (half-normal on τ, SD scale `scale`), `cauchy` (half-Cauchy, `scale`) | — (required) | include the two fences plus one calibrated commensurate prior; choose `scale` by simulating type I error over a drift range | small concurrent arm (prior dominates) |
| `scale` | inside `method.borrow` | scale of the half-normal / half-Cauchy prior on τ (τ is an SD) | — (package examples: normal 0.5, cauchy 2.0) | smaller scale → τ near 0 → more borrowing; half-Cauchy(2) kept type I error at noborrow's level under adverse drift, half-normal(0.5) did not (runs/4) | after calibration; scales below about 0.5 are not reliably sampled (runs/3) |
| `chains`, `iter`, `warmup`, `thin` | `commensurate.*` | MCMC | 2, 4000, iter/2, 1 | at least 4 × 2000 (runs/4); check R-hat / divergences on `stan.obj` | divergences remain at any chain length (centred parametrisation, runs/3) |
| `alternative` | `commensurate.*` | direction of the test: `"greater"` (log-OR/mean diff > 0) or `"less"` (log-HR < 0 = benefit) | `"greater"` | match the endpoint: survival benefit is `"less"` | — |
| `sig.level` | `commensurate.*` | reject if P(θ in direction) > 1 − sig.level; CrI = quantiles (sig.level, 1 − sig.level) | 0.025 | protocol α | — |
| `seed` | `commensurate.*` | Stan seed | random | fix for reproducibility | always fix |

Fixed inside the package (not tunable): improper flat priors on θ, γ_EC, γ_CC (except the commensurate link), β and
the Weibull shape; commensurate link only on the intercept.

## psborrow2 (needs CmdStan), for the cross-check and the weighting route

`create_analysis_obj(data_matrix = create_data_matrix(…, weight_var = "w"), outcome = outcome_*(…, baseline_prior,
…), borrowing = borrowing_hierarchical_commensurate(ext_flag_col, tau_prior), treatment = treatment_details(…))`
then `mcmc_sample(…)`. Knobs: `tau_prior` (prior on τ as a **precision**: gamma, half-normal, …), `baseline_prior`
(prior on the external baseline), `trt_prior`, covariate priors (`add_covariates`), weights column (`weight_var` in the
`outcome_*` call; each patient's log-likelihood is multiplied by it), CmdStan chains / iterations. Settings used:
runs/1 (Gamma(0.5, b), b = 0.125 and 2; Normal(0, 1000) elsewhere; 4 chains × 15000 iterations, 5000 of them warmup),
runs/5 (the vignette's), runs/6 (PS/(1−PS) weights divided by their maximum; Gamma(0.5, 0.125) and Gamma(0.001, 0.001);
4 chains × 7500 iterations, 2500 warmup). Its commensurate
step is also centred (`alpha[1] ~ normal(alpha[2], sqrt(1/tau))`), so it can diverge when the precision is large.

Prior on the SD vs prior on the precision: psBayesborrow's half-normal / half-Cauchy on σ and psborrow2's priors on
1/σ² are different families. Gamma(shape 0.5, rate b) on the precision is the density ∝ σ⁻² exp(−b/σ²) on σ; runs/1
compares the two packages on that prior by importance reweighting.

## Settings used in `smoke_test.R` (2026-10-19)

- Data: seed 20261019; trial 100 treated + 50 controls; external pool 300 (cov1 mean 0.4 vs 0, cov2 prevalence 0.55 vs
  0.40, cov3 N(0, 1)); binary logit −1 + 0.5·cov1 + 0.5·cov2 − 0.3·cov3 + log(1.8)·treat; survival log-hazard
  −3 + 0.3·cov1 + 0.3·cov2 − 0.2·cov3 + log(0.7)·treat, censoring U(12, 36).
- `psmatch(study ~ cov1 + cov2 + cov3, n.EC = 50, method.whomatch = "conc.treat", method.matching = "optimal",
  method.psorder = NULL)`.
- `commensurate.bin(y ~ cov1 + cov2 + cov3, method.borrow = list(noborrow, fullborrow, normal 0.5, cauchy 2.0),
  chains = 2, iter = 600, alternative = "greater", sig.level = 0.025, seed = 101)`.
- `commensurate.t2e(Surv(time, status) ~ cov1 + cov2 + cov3, method.borrow = list(noborrow, normal 0.5), chains = 2,
  iter = 600, alternative = "less", seed = 102)`.
- Results: binary posterior mean log-OR noborrow 0.346, fullborrow 0.655, normal0.5 0.542, cauchy2 0.386 (truth 0.588);
  survival log-HR noborrow −0.592, normal0.5 −0.547 (truth −0.357; Cox on trial only −0.608).
