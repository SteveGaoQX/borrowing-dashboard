# A4 Commensurate prior — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

A hierarchical prior that links a current-trial parameter θ to its historical counterpart θ₀ by
θ | θ₀, τ ~ N(θ₀, 1/τ), with the commensurability parameter τ given a hyperprior and estimated jointly with
everything else (Hobbs, Carlin, Mandrekar & Sargent 2011; Hobbs, Sargent & Carlin 2012). If the current and
historical data agree, the posterior of τ is large (precision form) and the current estimate is pulled towards the
historical one; if they disagree, τ is small and borrowing is withdrawn. Unlike a power prior, the amount of
borrowing is not a fixed weight but a posterior quantity.

The platform version (register `COMMENSURATE` 2.0) is psborrow2's hierarchical commensurate prior, fitted with CmdStan
to one row per patient: separate control intercepts for the pooled external controls (α_ext) and the current trial
(α_c), α_c ~ N(α_ext, 1/τ), τ ~ Gamma(a, b), an unborrowed treatment coefficient β, and covariate slopes shared by
current and external patients. Binary: logistic model, β a log-OR conditional on the covariates; p_control,
p_treatment and the risk difference are averaged over the current-trial participants (g-computation). Continuous:
normal model with one outcome sd for all patients, estimated; the mean difference is β. Covariates come from the
participant-level records; without them the summary data are fitted without covariates (one row per patient from the
counts, or pseudo-patients with each arm's exact mean and sd).

## When to use it

- One external / historical control cohort (or several that can reasonably be pooled), binary or continuous endpoint,
  and the goal is to augment the current control arm with data-driven discounting, optionally adjusting for baseline
  covariates measured in both the current trial and the external controls.
- When a single weight in [0, 1] is not required: the output is a posterior for τ and for the intercept gap
  α_c − α_ext, not a mixture weight; no prior ESS is reported.
- With **several** historical studies whose between-study heterogeneity matters, prefer MAP / robust MAP (A5) or
  BHM / EXNEX (A7): pooling them into one cohort, as psborrow2 and the platform engine do, ignores that heterogeneity.

## Edge cases and failure modes

- **τ is weakly identified, so its prior is the most important setting.** With one external cohort, the data inform
  τ through a single difference α_c − α_ext. Its posterior is therefore driven largely by the hyperprior; the default
  Gamma(0.001, 0.001) on the precision is not vague: it puts its mass at both extremes (near-zero and very large τ), so
  it tends to borrow almost nothing or almost everything. Compare it with Gamma(1, x) (a smaller x borrows more) and
  report the sensitivity (register `param_guide.tau_prior`, `support_boundaries`).
- **Prior-data conflict.** Borrowing is withdrawn gradually, not switched off: in the engine tests p_c stays below
  0.5 under 30% vs 70% conflict (test-commensurate.R), i.e. some pull towards the external rate remains. How fast it
  is withdrawn is set by the τ hyperprior — a design choice to prespecify.
- **Sampling geometry.** The centred form α_c ~ N(α_ext, 1/√τ), which psborrow2 uses, creates a funnel between τ and
  α_c. The platform runs it with adapt_delta 0.95 and max_treedepth 12 and reports divergent transitions, R-hat and
  bulk ESS in the result. Binary under Gamma(0.001, 0.001), out of 20,000 draws: 41 diverged on the agreeing test data
  and 1 on the conflicting test data, 115 on `synthetic_concordant_v1` and 516 on `synthetic_conflict_v1`; on those two
  examples adapt_delta 0.99 brings this down to 2 and 25 (at 1.5 to 2.5 times the run time), and Gamma(0.5, 0.125) to
  0 and 0, while the posterior means of p_c and RD move by less than 0.002 across adapt_delta. The continuous test data
  had none. The psBayesborrow smoke run (centred, no adapt_delta control) had 94/2000 and 71/2000. The in-house
  reference program is non-centred. Always check R-hat and divergences.
- **Definitions are not interchangeable.** τ is a precision in psborrow2 / hdbayes / the engine but a standard
  deviation in psBayesborrow (larger = less borrowing); hdbayes puts one τ on every regression coefficient with a
  spike-and-slab prior. The "same τ prior" in two packages gives two different models.
- **Treatment effect is not borrowed** in the platform form; only the control intercept is.
- **Covariates** enter as main effects with slopes shared by current and external patients (no covariate-by-treatment
  interaction); a covariate that takes one value in every record is refused. With covariates the binary treatment
  coefficient is a conditional log-OR, so the risk difference is reported as the average over the current-trial
  participants rather than as plogis(α_c + β) − plogis(α_c).
- **Continuous outcome sd.** One sd for all patients (both current arms and the external controls), estimated; the arm
  sds of the summary data are not used, and differences between them (or between the historical study means, which are
  pooled into one external mean) end up in that sd.
- **Improper priors in psBayesborrow.** Its Stan files (e.g. `inst/stan/BinNormal.stan`) give no prior to the
  log-OR, the external log-odds or covariate coefficients (flat). Posteriors are proper here because the binomial
  likelihoods are informative, but sparse cells (0 or n events) can make them improper or unstable.
- **psBayesborrow needs ≥ 1 covariate** (`y ~ 1` errors); see README.

## Endpoints

Binary and continuous (psborrow2 wrapper; checked against the in-house reference programs on the same model without
covariates, against psborrow2's own full-borrowing and separate-intercept fits at the τ limits with covariates, and
against the hand-computed g-computation of the draws). The in-house reference programs (binary rstan; continuous
quadrature over τ and Stan, arm sds known) are checked against the exact matrix-form posterior and the pooling /
no-borrowing limits. Count and survival exist only in other packages with different definitions (README endpoint table); survival versions in the literature are Weibull (Hobbs 2012),
PWE (Hobbs 2013), Cox / PWE-mixture with a smoothed baseline (Murray 2014, 2015).

## References

Hobbs BP, Carlin BP, Mandrekar SJ, Sargent DJ (2011) Biometrics 67:1047–1056 · Hobbs BP, Sargent DJ, Carlin BP
(2012) Bayesian Analysis 7:639–674 · Hobbs BP, Carlin BP, Sargent DJ (2013) Clinical Trials 10:430–440 · Murray TA,
Hobbs BP, Lystig TC, Carlin BP (2014) Biometrics 70:185–191 · Murray TA, Hobbs BP, Carlin BP (2015) Annals of Applied
Statistics 9:1549–1570 · Viele K et al. (2014) Pharmaceutical Statistics 13:41–54 · Alt EM et al. (2026) hdbayes,
R Journal 18(1) · psborrow2 (Genentech, CRAN 0.0.5.1) · psBayesborrow (CRAN 1.1.0).

## Survival prototype (development mode)

The in-house COMMENSURATE_SURV extension uses prespecified piecewise-exponential intervals, pooled historical controls, independent normal historical log-hazard priors, one shared Gamma precision, and a proportional treatment log hazard ratio. Independent censoring and no covariates are assumed. It is validation-pending; see runs/6-10 for numerical evidence and limitations. The estimand Gamma hazard priors used by other survival methods are not used in this model.
