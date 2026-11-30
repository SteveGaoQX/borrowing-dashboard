# B6 — PS-adjusted commensurate prior: method metadata

DRAFT — not yet reviewed (round-1 agent 2026-10-19; edge cases updated with the validation runs by Sijia, 2026-11-23)

## What it does

1. **Design stage (covariates).** Estimate a propensity score for being in the current trial given baseline covariates
   (logistic regression by default). Either *match* external controls to trial patients and keep a fixed number of them
   (psBayesborrow `psmatch`: optimal / nearest / cluster-based matching, matched to the treated arm, the concurrent
   controls or both), or *weight* external controls (psborrow2: any weights passed as a column, e.g. ATT weights from
   WeightIt/MatchIt). This removes measured covariate imbalance.
2. **Analysis stage (outcome).** Regression model with treatment and covariates in which the external controls have
   their own baseline (intercept) γ_EC linked to the concurrent controls' γ_CC by γ_CC ~ N(γ_EC, τ) — the commensurate
   prior. τ is estimated: if the outcome levels agree, τ is small and the external controls inform γ_CC (borrowing); if
   they disagree, τ grows and borrowing fades. Treatment effect θ is estimated from the trial (it is not borrowed).
3. **Decision.** Posterior probability that θ is beyond 0 compared with 1 − α (psBayesborrow: one-sided, sig.level 0.025).

Psborrow2 and psBayesborrow differ in τ (precision vs SD), its prior, the PS route (weights vs matching) and the
likelihoods offered (see README). In psBayesborrow the covariate coefficients β are common to all sources, so
covariate effects are fully pooled; only the baseline is commensurate.

## When to use it

- An external control cohort with patient-level covariates whose distribution differs from the trial, and an outcome
  model that is plausibly the same after adjustment.
- Binary, continuous or time-to-event (Weibull PH here; Exp/PWE in psborrow2) outcomes; a Bayesian decision rule.
- When a single, data-driven amount of borrowing for the whole external cohort is wanted (not patient-level selection).

## Edge cases and failure modes

- **Outcome drift the covariates cannot explain** (unmeasured confounding, time trends, endpoint definition) shows up
  as γ_EC ≠ γ_CC. The commensurate prior reduces borrowing only to the extent the data can tell the baselines apart;
  with few concurrent controls it cannot, and a biased external cohort is partly borrowed. Small concurrent arms are
  exactly where borrowing is wanted, so calibrate the τ prior by simulation (type I error over a drift range).
- **τ prior dominates in small samples.** With one external source, τ is weakly identified; a half-Cauchy with a large
  scale lets τ be large (little borrowing), a tight half-normal forces borrowing (smoke test, binary: posterior median
  τ 0.42 under half-normal(0.5) vs 1.12 under half-Cauchy(2); posterior log-OR 0.542 vs 0.386). Report the prior.
  In 500-replicate simulations (runs/4) half-normal(0.5) raised the type I error to 0.060 when the external controls
  had a lower response (odds ratio 1/1.5), half-Cauchy(2) kept it at 0.042 (noborrow 0.044, fullborrow 0.090).
- **Sampling.** The hierarchical τ creates a funnel, and psBayesborrow writes the model in the centred form
  (`gammaCC ~ normal(gammaEC, tau)`) without exposing `adapt_delta`. Longer chains do not help: 96–100 % of fits had
  divergent transitions in runs/4 (2–8 % of draws), and for small τ scales 7–31 % of draws diverge (runs/3).
  Integrating τ out removed the divergences in the prototype (ENGINE_PROPOSAL.md). Report divergences and R-hat.
- **Matching discards data and adds randomness.** psmatch with `"optimal"` keeps 1:1 matches then samples n.EC; results
  vary with the RNG (psmatch draws random numbers, so the matched set depends on everything drawn before it) and with
  the MatchIt version, and n.EC is a design choice. Poor overlap → matched controls still differ (smoke test: SMD on
  cov1 −0.26 before, −0.13 after matching 50 of 300). Weighting (psborrow2) keeps every external control with a PS weight instead; on the same data
  the two routes give different pooled answers (binary fullborrow log-OR 0.643 matched vs 0.433 weighted, runs/2 and 6).
- **Flat priors.** psBayesborrow puts improper flat priors on θ, γ and β; with separation (binary) or few events the
  posterior can be improper or the sampler can drift.
- **Not the same prior across packages.** Given the same (matched) data, psBayesborrow and psborrow2 fit the same
  likelihood (only the control intercepts are linked, covariate coefficients shared), but put the borrowing prior on
  the SD vs the precision, in families that do not overlap. With the priors aligned by importance reweighting they
  agree within 2 Monte Carlo SE for continuous and survival; for binary the two seed sets pooled give z = 2.11, a gap
  of 0.005, about 1 % of the posterior SD (runs/1); with each package's default priors they are
  different methods.
- **"Vague" precision priors are not neutral.** psborrow2's Gamma(0.001, 0.001) on the precision puts its mass at very
  small and very large precisions; with agreeing data it led to strong borrowing (runs/6), with conflicting data to
  little borrowing (runs/5).
- **Count endpoints:** no package.

## Validation

See `runs/README.md` and `runs/<k>/CHECK.md` (2026-11-23): cross-check of the two packages (runs/1), fences against
maximum likelihood (runs/2), degenerate τ (runs/3), operating characteristics against drift (runs/4), psborrow2's own
vignette (runs/5) and psborrow2's weighting route on the smoke-test data (runs/6).

## References

- Hobbs BP, Carlin BP, Mandrekar SJ, Sargent DJ (2011). Hierarchical commensurate and power prior models for adaptive
  incorporation of historical information in clinical trials. *Biometrics* 67:1047–1056.
- Hobbs BP, Sargent DJ, Carlin BP (2012). Commensurate priors for incorporating historical information in clinical
  trials using general and generalized linear models. *Bayesian Analysis* 7:639–674.
- Zhao H, Hobbs BP, Ma H, Jiang Q, Carlin BP (2016). Combining non-randomized and randomized data in clinical trials
  using commensurate priors. *Health Serv Outcomes Res Methodol* 16:154–171.
- Lewis CJ, Sarkar S, Zhu J, Carlin BP (2019). Borrowing from historical control data in cancer drug development: a
  cautionary tale and practical guidelines. *Stat Biopharm Res* 11:67–78.
- Lin J, Gamalo-Siebers M, Tiwari R (2018). Propensity score matched augmented controls in randomized clinical trials:
  a case study. *Pharm Stat* 17:629–647.
- Wang X, Suttner L, Jemielita T, Li X (2022). *J Biopharm Stat* 32:170–190 (PS + commensurate prior, binary).
- psborrow2 and psBayesborrow package documentation (CRAN).
