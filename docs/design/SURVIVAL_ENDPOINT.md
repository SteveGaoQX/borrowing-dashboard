# Survival endpoint, first batch (2026-10-27)

## Power priors on survival: hdbayes (PP_FIXED 2.0, NPP 2.0; 2026-12-20)

Steve, 2026-12-20 (method cards items 21 and 22): PP_FIXED and NPP on a survival endpoint keep only the source's
proportional-hazards model (Psioda, Soukup & Ibrahim 2018) and wrap hdbayes 0.2.0.

**Model** (`engines/R/35_engine_power_prior_survival.R`). Piecewise-exponential on the dataset's time breaks, hazard
lambda_k x exp(log_hr x treatment + x'gamma) in interval k. The baseline hazards lambda_k are shared by the current and the
external controls (hdbayes' default initial prior half-normal(0, 10) on each, or the plan's `baseline_prior` sd); log_hr is
the treatment coefficient with the plan's `log_hr_prior` and is not borrowed; covariate slopes N(0, 10^2), shared and
discounted with the external data. PP_FIXED: hdbayes `pwe.pp`, every external patient's log likelihood x a0. NPP: hdbayes
`pwe.npp`, a0 ~ Beta(c, d), the power prior divided by C(a0); log C(a0) from hdbayes' `pwe.npp.lognc` (MCMC from the power
prior and bridge sampling) on an a0 grid (default 0, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.065,
0.08, 0.1, 0.125, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, ..., 1; log C(0) = 0 exactly), interpolated linearly inside hdbayes' Stan program. Each log C(a0) value depends only on the
external data, the priors, a0, the MCMC settings and the seed (its seed is derived from the run's seed and a0, not from
its place in the grid); values are kept under a hash of those (memory and `DYNBORROW_CMDSTAN_CACHE/hdbayes_lognc/`, one
file per external data set, written atomically) and reused, so a run is reproducible whatever is in the cache.

**Grid refinement (NPP).** A fixed grid can be too coarse where the a0 posterior sits. log C is convex, so linear
interpolation overstates it inside a gap and pushes posterior mass out of the gap. Two cases from Codex's review, each
with a single time interval:
- a precise, conflicting history (control 30 events / 1500 exposure, treatment 20 / 1500, history 5000 / 100000):
  numerical integration gives E[a0] 0.00170 and control survival 0.577; the fixed grid gave 0.0075 and 0.520 (the mass
  sits below its first positive value);
- a history with no events in 10000 exposure (control 4 / 100, treatment 3 / 100) on the grid 0, 1e-4, ..., 2e-3, 1:
  numerical integration gives E[a0] 0.00997 and S_c(10) 0.751; even with the exact log C interpolated that grid gives
  0.0047 and 0.705, and the interpolated posterior's central 99% holds 18 grid values, so counting values inside it
  cannot detect the problem.

After each fit the grid is judged on a window W = [lo / 4, min(1, 4 hi)] around the central 99% [lo, hi] of the a0 draws
(`npp_survival_refine`): the first positive value must lie at or below W (values are added from lo / 16 up to it), and
in every gap meeting W the estimated error of linear interpolation, (gap width)^2 / 8 x the curvature of log C, must be
at most 0.05. The curvature comes from the second divided differences of the computed log C at the two ends of the gap
(log C(0) = 0 included), times the ratio of the gap's ends because it grows towards 0; a gap over the limit is cut into
enough parts spaced evenly on the log scale. The model is refitted on the finer grid, at most four times; a warning
names a grid that still does not pass. The diagnostics report `a0_grid`, `lognc`, `a0_grid_refinements`,
`a0_grid_resolved` and `lognc_max_interpolation_error`. Checked offline with the exact log C on both cases above and
five ordinary ones: the check passes only where the interpolated posterior matches the exact one (E[a0] within 0.1%).
The default grid (26 values) is spaced so that most data need at most one refinement (a few values and one refit).
With hdbayes (8,000 draws), one refinement each: the first case gives E[a0] 0.00149 (MCSE 0.00003) and control survival
0.577 (52 grid values); the second, from Codex's grid, 0.00956 (MCSE 0.00027) and 0.747 (63 values), and from the
default grid 0.0106 and 0.757 (46 values). Control survival agrees with numerical integration within 0.005. log C at the
refined values is within 0.013 of the exact integral and the interpolation is checked separately, so the remaining gap
in E[a0] on the first case (0.00149 against 0.00170) comes from sampling a0's long right tail, not from the grid; the R
test allows 4 MCSE plus 10%. Cost: the first case takes several minutes the first time (a 5000-event history, about
50 log C fits), seconds once cached; the whole hdbayes test file took 8.4 minutes with an empty log C cache.
RMST, survival at t\* and the log HR come from the same draws; the decision rules read those draws. The plan's
Gamma control and treatment priors are not used (a warning says so). hdbayes' Stan programs are compiled into our CmdStan
cache, not into the package library (instantiate's default), so the fit objects and their diagnostics stay available; the
data are built by hdbayes' own `get.pwe.stan.data.pp` / `get.pwe.stan.data.npp`, and hdbayes is pinned to 0.2.0.

**Data.**
- Covariates: when the dataset has participant-level records with covariates for the current trial and every external
  study, and `adjust` is true (the default), the records are used (time beyond the last break censored there). The log HR
  is then conditional on the covariates, labelled so, and RMST and survival are averaged over the current-trial
  participants draw by draw (g-computation, `assemble_survival(population =)`). The records must reproduce the interval
  summaries of the dataset (events exactly, exposure to 1e-6); otherwise the summary route is used with a warning. An
  external study's `n` is optional on survival: without it the record count of the external studies is not checked (the
  events and exposure check still is); PSKM, which shares the record reader, still needs `n`.
- Summary-only data: each arm and each external study is turned into whole pseudo-patients with exactly its events r_k and
  exposure E_k per interval. The PWE log likelihood of a group with one linear predictor is sum_k r_k (log lambda_k + eta) -
  exp(eta) lambda_k E_k, which depends on the records only through (r_k, E_k), so the fit is exact. Construction, from the
  last interval back: S patients are still followed after interval k, n_k = max(r_k, ceil((E_k - len_k S) / len_k)) patients
  end in it (r_k with an event, the rest censored), sharing the remaining exposure. This is the smallest number of patients
  that fits, so it fails only when no set of whole patients has those summaries; then the run is refused with the interval
  named (e.g. less exposure in an interval than the patients still at risk must spend there; events in an interval with no
  exposure of its own; exposure later but none in the first interval, which needs late entry).
- Before every fit the events and exposure per interval are recomputed from hdbayes' Stan data and checked against the
  dataset; the first design-matrix column must be the treatment indicator.

**Refusals and corner cases.**
- One a0 for all external studies (hdbayes stacks them): a vector a0 with different values is refused for engine hdbayes
  (equal values are accepted); per-study a0 needs engine `analytic`.
- NPP needs at least one external study; `a0_grid` must increase strictly from 0 to 1 with at least 3 values.
- Settings of one engine given to the other are refused (`grid_size` belongs to quadrature; `baseline_prior`, `mcmc`,
  `a0_grid` to hdbayes).
- MCMC: at least 2 chains and 1,000 retained draws; divergences, Rhat and ESS warnings as for the other CmdStan engines;
  NPP also warns when a log C(a0) fit has bulk ESS < 1,000 or Rhat > 1.1. The log C(a0) fits use hdbayes' 1,000 warmup +
  1,000 draws per chain.
- No external study (PP_FIXED): the model is fitted to the current trial alone, weight 0. An external study with no
  follow-up in the time breaks (0 events and 0 exposure everywhere) gives no rows; when the external studies' summed
  exposure is 0 (on the records route too, e.g. every external patient censored at time 0), PP_FIXED fits the current
  trial alone with a warning ("nothing is borrowed") and NPP is refused.
- Comparison block: plug-in Gamma(vague shape + a0 sum_h r_hk, vague rate + a0 sum_h E_hk) per interval (NPP at the
  posterior mean a0), so the borrowed fraction is a0; hdbayes' half-normal initial prior and the covariate effects are not
  counted.
- **a0 = 0 / 1 is NO_BORROW / FULL_POOL**: the anchors' default engine (NO_BORROW / FULL_POOL 2.0) is hdbayes, pwe.post
  on the current trial and pwe.pp at a0 = 1, with the same rows, covariates and priors. Their engine `analytic` keeps
  the closed form (independent Gamma hazards per arm and interval) as a reference; benchmarks and stored specs name it.
- Replay: a saved survival PP_FIXED 1.x / NPP 1.x analysis is refused (reproduce it at commit cbc8de3); binary and
  continuous are unchanged.

**Studio and agent.**
- Covariates: `data_requirements.participant_level` is given per endpoint for PP_FIXED and NPP (binary and continuous
  false, survival optional, `MethodEntry.participant_level(endpoint)`). On survival they are in both the adjusted and the
  unadjusted list like COMMENSURATE: the Studio passes `adjust` from the analyst's covariate answer, labels a result
  regression-adjusted when it fitted covariates, and the screening reads the fitted covariates from
  `conflict_diagnostics.covariates`. They can adjust only with engine hdbayes and when the current trial and every
  external study come as participant-level records (`screening.covariates_possible`, the one rule for the screening, the
  Studio helpers and the planning tools); otherwise they are unadjusted only. A stored result counts as adjusted only
  when it came from hdbayes and lists fitted covariates. The Studio helpers that classify methods take the dataset.
- Survival curves: a result's treatment curve is drawn as its own (PH) curve when it comes from hdbayes
  (`views.ph_treatment` decides by the result's engine), so a power prior is never shown with the anchors' shared curve.
- log HR: each result carries its own label (marginal, or conditional on the covariates it fitted). The survival card,
  the forest plot of `log_hr` and the explanation prompt (explanation-v0.4) use each result's label and say so when a run
  has both kinds; the planning prompt (planning-v0.18) lists NPP on survival and the two engines of each.
- Gates: the NPP log_hr refusal for engine quadrature covers a sensitivity grid on `engine` as well.
- Not done here: the Studio's runtime estimate reads the default engine by validating empty params, which fails for
  PP_FIXED (a0 has no default) and falls back to the analytic estimate; that helper is fixed on another branch.
- Saved plans: the runner fills a plan's missing `engine` with today's default and stamps today's method version, so an
  approved older survival plan with PP_FIXED or NPP and no `engine` would now run hdbayes under the same plan hash. The
  general fix (store the resolved engine and version in the approved plan) is being added on another branch; survival
  PP_FIXED / NPP plans need it too (old ones: engine analytic / quadrature, or re-confirmation).

**Engines.** `engine: hdbayes` is the survival default. The previous engines stay as named references: PP_FIXED `analytic`
(`engine_pp_fixed_survival`, independent Gamma hazards per arm, per-study a0, log HR by a separate PH quadrature; the
shelved EB_PP survival engine calls it) and NPP `quadrature` (`engine_npp_quadrature_survival`, Zhenyu Tan's, Gamma hazards with closed-form C(a0), no
log HR; its log_hr refusal now applies only to it). Zhenyu's `28_engine_npp_survival.R` is kept as that reference and in
its tests. No benchmark script stored survival PP_FIXED / NPP results, so none needed pinning.

**Not done.**
- psborrow2: it has no normalized power prior; hdbayes has the fixed and the normalized power prior in one package with
  one set of default priors.
- BayesPPDSurv: its normalized version does not share the baseline hazard between current and external data, so in our
  use it borrows nothing on the control hazard.
- Per-study a0 under hdbayes; covariates from interval summaries (impossible); non-PH power priors (hdbayes `aft.pp`,
  `curepwe.pp`).

**Checks** (`engines/tests/testthat/test-survival-power-prior-hdbayes.R`, CmdStan, small fits): pseudo-patients
reproduce the summaries (fixed and 20 random simulated cases) and impossible summaries are refused; hdbayes' own R
log likelihood (`pwe_lpdf`) of the Stan data equals the interval Poisson form at random parameters; with the priors made
equal (baseline half-normal sd 1e4, previous engine Gamma(1, 1e-8)) the log HR posterior mean equals the previous engine's
exact PH quadrature within 4 MCSE and its sd within 5%; under PH the RMST rule at 0 and the log HR rule give the same
probability; a0 = 0 equals hdbayes' `pwe.post` on the current data; two external studies under one a0 equal their summed
data as one study; hdbayes' log C(a0) equals the exact one-dimensional integrals sum_k log int 2 phi(l; 0, 10)
exp(a0 (r_k log l - E_k l)) dl within 0.05 on every grid value; on Codex's one-interval case the refined grid's E[a0] and
control survival match numerical integration (a0 on a log grid from 1e-12, the log hazard on a fine grid, the log HR
integrated out of the treatment arm); external studies without follow-up and without `n`; the NPP a0 falls from about 0.6 to below 0.25 when the
external hazards are three times the current control's; the cached log C(a0) gives the same numbers; the covariate route
on `synthetic_pskm_v1` (its covariates in the diagnostics); dispatch, refusals and version refusal. Python: register
defaults, gates and engine parity (`tests/test_survival.py`, `tests/test_survival_npp.py`, `tests/test_screening.py`);
the Python tests that check the rest of the pipeline run PP_FIXED / NPP on the reference engines (CI's R library has no
hdbayes and CI installs no CmdStan for it), and one test runs the default engines end to end where hdbayes, cmdstanr and
CmdStan are present (skipped otherwise); the execution site of the hdbayes engines follows `DYNBORROW_LOCAL_STAN`.

**Comparison with the previous engines** (`codebase/methods/A1_pp_fixed/runs/survival_hdbayes/compare.R`, results
`compare_results.md` / `.json` there; 20,000 draws, t\* default, plan priors Gamma(0.001, 0.001) unless stated; MCSE of
the hdbayes log HR 0.001-0.004, of the NPP a0 about 0.002):

Datasets: test_helper = `surv_dataset()` of the R tests (3 intervals, two external studies, summaries);
synthetic_survival_v1 (6 intervals, three external studies); synthetic_pskm_v1 (records with covariates);
conflict = test_helper with external hazards about three times the current control's.

| dataset | run | log HR (sd) | RMST diff (sd) | S_c(t\*) | S_t(t\*) | a0 (sd) |
|---|---|---|---|---|---|---|
| test_helper | PP_FIXED a0 0.5, previous (analytic) | -0.485 (0.311) | 0.80 (0.56) | 0.652 | 0.768 | 0.50 |
| test_helper | PP_FIXED a0 0.5, previous, Gamma(1, 1e-8) | -0.534 (0.310) | 0.57 (0.58) | 0.638 | 0.721 | 0.50 |
| test_helper | PP_FIXED a0 0.5, hdbayes | -0.535 (0.313) | 0.98 (0.53) | 0.639 | 0.764 | 0.50 |
| test_helper | NPP, previous (quadrature) | — | 0.80 (0.56) | 0.652 | 0.768 | 0.61 (0.25) |
| test_helper | NPP, previous, Gamma(1, 1e-8) | — | 0.57 (0.58) | 0.639 | 0.721 | 0.61 (0.25) |
| test_helper | NPP, hdbayes | -0.529 (0.312) | 0.97 (0.53) | 0.640 | 0.764 | 0.62 (0.25) |
| synthetic_survival_v1 | PP_FIXED a0 0.5, previous (analytic) | -0.175 (0.164) | 0.88 (0.86) | 0.417 | 0.515 | 0.50 |
| synthetic_survival_v1 | PP_FIXED a0 0.5, previous, Gamma(1, 1e-8) | -0.209 (0.163) | 0.48 (0.85) | 0.404 | 0.433 | 0.50 |
| synthetic_survival_v1 | PP_FIXED a0 0.5, hdbayes | -0.209 (0.163) | 1.09 (0.83) | 0.403 | 0.478 | 0.50 |
| synthetic_survival_v1 | NPP, previous (quadrature) | — | 0.90 (0.88) | 0.414 | 0.515 | 0.56 (0.26) |
| synthetic_survival_v1 | NPP, previous, Gamma(1, 1e-8) | — | 0.58 (0.93) | 0.392 | 0.433 | 0.51 (0.28) |
| synthetic_survival_v1 | NPP, hdbayes | -0.215 (0.169) | 1.12 (0.87) | 0.401 | 0.478 | 0.59 (0.25) |
| synthetic_pskm_v1 | PP_FIXED a0 0.5, previous (analytic) | -0.334 (0.131) | 2.69 (1.12) | 0.145 | 0.263 | 0.50 |
| synthetic_pskm_v1 | PP_FIXED a0 0.5, previous, Gamma(1, 1e-8) | -0.374 (0.130) | 2.37 (1.08) | 0.125 | 0.223 | 0.50 |
| synthetic_pskm_v1 | PP_FIXED a0 0.5, hdbayes | -0.265 (0.131) | 2.02 (1.00) | 0.172 | 0.246 | 0.50 |
| synthetic_pskm_v1 | NPP, previous (quadrature) | — | 2.71 (1.12) | 0.144 | 0.263 | 0.61 (0.24) |
| synthetic_pskm_v1 | NPP, previous, Gamma(1, 1e-8) | — | 2.38 (1.08) | 0.125 | 0.223 | 0.60 (0.24) |
| synthetic_pskm_v1 | NPP, hdbayes | -0.260 (0.130) | 1.98 (0.99) | 0.176 | 0.248 | 0.68 (0.21) |
| conflict | PP_FIXED a0 0.5, previous (analytic) | -1.339 (0.295) | 3.24 (0.56) | 0.368 | 0.768 | 0.50 |
| conflict | PP_FIXED a0 0.5, previous, Gamma(1, 1e-8) | -1.360 (0.295) | 2.97 (0.58) | 0.360 | 0.721 | 0.50 |
| conflict | PP_FIXED a0 0.5, hdbayes | -1.362 (0.292) | 3.39 (0.52) | 0.361 | 0.765 | 0.50 |
| conflict | NPP, previous (quadrature) | — | 1.54 (0.82) | 0.563 | 0.768 | 0.05 (0.07) |
| conflict | NPP, previous, Gamma(1, 1e-8) | — | 1.67 (0.87) | 0.505 | 0.721 | 0.10 (0.13) |
| conflict | NPP, hdbayes | -0.967 (0.373) | 2.15 (0.83) | 0.501 | 0.765 | 0.11 (0.14) |

Where they differ and why:
- **log HR and control survival: the baseline prior.** With the previous engine's priors set to Gamma(1, 1e-8) (flat on
  the hazard, as hdbayes' half-normal(0, 10) nearly is), its log HR and S_c(t\*) equal hdbayes' to the third decimal (e.g.
  -0.534 vs -0.535 and 0.638 vs 0.639 on the test dataset). The default Gamma(0.001, 0.001) is flat on the log hazard;
  with 3-8 events per interval the one-event difference in effective shape moves the log HR by about 0.05 (a sixth of its
  sd). The half-normal sd itself does not matter (sd 1e4 gives the same numbers).
- **RMST difference and treatment survival: PH vs independent hazards.** The previous engine gives the treatment arm its own
  hazard in every interval from its own data; hdbayes ties it to the shared baseline through one log HR, so the treatment
  curve borrows its shape. On the test dataset the RMST difference is 0.98 (hdbayes) vs 0.80 (previous, Gamma(0.001)) or
  0.57 (previous, Gamma(1)); S_t(t\*) 0.764 vs 0.768 or 0.721. With few treatment events per interval the previous
  engine's treatment curve depends on the vague prior, the PH curve does not. Since the log HR agrees once the priors
  match, the RMST gap is the model (PH vs independent hazards), not the fit.
- **NPP a0: the baseline prior, then PH.** Under conflict the previous engine with its default Gamma(0.001, 0.001) cuts a0
  to 0.05; with the priors matched it gives 0.10, about as hdbayes does (0.11; S_c 0.505 vs 0.501), so that gap is the prior (the
  vague prior's C(a0) falls faster near a0 = 0). With the priors matched hdbayes' a0 is still somewhat higher where the
  data agree (0.62 vs 0.61 on the test dataset, 0.59 vs 0.51 on synthetic_survival_v1): under PH the treatment arm also
  informs the shared baseline shape and so a0, which the previous engine (control arm only) cannot. Linear interpolation
  of log C(a0) and MCMC error (MCSE about 0.002) are small beside this.
- **synthetic_pskm_v1: covariates.** hdbayes adjusts for age_std, stage3, ecog1 from the records: the log HR is
  conditional (-0.27 vs the previous engine's unadjusted -0.33, or -0.37 with matched priors), RMST is averaged over the
  current-trial participants (difference 2.02 vs 2.69), and a0 is higher (0.68 vs 0.61) because the external controls
  agree better once the covariates are accounted for. This is a different estimand, not a numerical difference.
- **One a0 vs per-study a0.** The comparison uses one a0 for both engines; per-study a0 is available only in the previous
  engine.
- Runtime: PP_FIXED 2-7 s; NPP 12-40 s the first time for an external data set (log C(a0) on the 26 default values
  plus the refinement: one on three datasets, two on synthetic_pskm_v1), about 10 s after that (cached log C, the main
  fit and its refit).


## A2 NPP extension (2026-11-06; now the reference engine `quadrature`)

`NPP` now supports survival/RMST through `engine_npp_quadrature_survival` in
`engines/R/28_engine_npp_survival.R`, dispatched from `engine_npp_quadrature`.
This adds a Beta-distributed common a0 to the existing Gamma-PWE power prior.
The historical studies share a0 across studies and intervals; interval hazards
are independent conditional on a0. Censoring is assumed independent.

Write A_k(a) = alpha + a D_Hk and B_k(a) = beta + a T_Hk. The normalized
conditional prior is Gamma(A_k, B_k) in shape/rate form. The current-control
marginal log likelihood for a is the sum over intervals of
`lgamma(A_k + D_Ck) - lgamma(A_k) + A_k log(B_k) - (A_k + D_Ck) log(B_k + T_Ck)`.
The Beta prior times this marginal likelihood is integrated by the shared
two-pass logit quadrature. A single a0 per posterior draw is used for every
control interval; treatment hazards are updated independently from treatment
data. Existing survival helpers produce the curves and RMST outputs.

This engine (NPP engine `quadrature`, chosen when any external study is interval summaries; hdbayes on records,
section above) gives the log HR from the closed-form engines' proportional-hazards working model
(`log_hr_gamma_quadrature`), its control prior mixed over the a0 nodes with a0's posterior weights
(`log_hr_gamma_mixture`, 25_survival.R): a cut, the same a0 posterior as for RMST and survival, from the current
controls; the treatment arm does not inform a0 (under the joint working-model posterior it would, and where
proportional hazards fail badly the two differ). No covariates or smoothing priors across intervals are supported.

Comparison ENE and prior-predictive metrics use a labelled Gamma plug-in prior at
posterior mean a0, consistent with the plug-in convention of other A2 endpoints.
They are not the information of the exact mixture. Survival/RMST summaries do
propagate a0 uncertainty. Tests live in `test-survival-npp.R` and
`tests/test_survival_npp.py`; these include independent adaptive integration.

## Original survival implementation

This first batch adds the survival endpoint end to
end, the way the continuous endpoint was added (docs/design/CONTINUOUS_ENDPOINT.md): dataset, plan, register, gates, R
engines, result, comparison block, the planning and explanation agents, and the Data, Methods and Results pages. Four
methods run on it:

| Method | Survival engine | Check (engines/tests/testthat/test-survival*.R, tests/test_survival.py) |
|---|---|---|
| NO_BORROW, FULL_POOL, PP_FIXED (engine `analytic`, the reference; default hdbayes, section at the top) | piecewise-exponential (PWE) hazards with conjugate Gamma power priors (`engines/R/25_survival.R`) | Gamma prior and posterior of every interval hazard in closed form; exact posterior means of S(t*) and of the RMST (by numerical integration) within Monte Carlo error; a0 = 0 / 1 equal NO_BORROW / FULL_POOL; RMST of a hazard vector equal to integrate(); the log-HR quadrature equal to integrate() of its one-dimensional posterior and close to the Poisson-regression estimate with flat priors |
| SURV_EXNEX | Jiayue's survborrowpaper 0.1.1 JAGS core, vendored (`engines/R/26_survborrowpaper_core.R`, engine `27_engine_surv_exnex.R`) | the numbers of Roychoudhury & Neuenschwander (2020, "RN2020") that the 2026-10-27 review reproduced (Fiocco data): Table 2 yearly survival and median survival for EX and EXNEX, the prior ENE 58.8 (paper 58), the posterior ENE (review 100 / 79, paper 96 / 76), the robust prior ENE 28.1; ex_probability = 1 / 0; the treatment-arm extension recovers a known log HR |

Design choices in this batch (proposed in the 2026-10-27 review of Jiayue's package,
`stat_ai/borrowing_review/survival_pwe_map_review_2026-10-27/`):

- The default estimand is the **RMST difference at t\***, computed per posterior draw under the PWE model.
- **Default t\*** = the smaller of the two current arms' maximum follow-up, capped at the last time break; the plan can
  set `estimand.t_star`.
- The **hazard ratio** is an alternative and is labelled: conditional if the model has covariates, otherwise marginal.
  Nothing here has covariates, so the only log HR offered is the marginal one.
- Each method is checked against its own matching truth in simulations (the OC grid for survival is deferred, below).
- Of Jiayue's package only the per-interval EXNEX is kept, renamed **SURV_EXNEX**; it needs a treatment arm. Report both
  the **prior ENE** and the **borrowed events** (the method's posterior ENE minus STRAT's).
- ENE is computed with the hyperpriors the analysis uses; the MAP derivation and the analysis share them.

## Data

- `endpoint.type = "survival"` with `endpoint.time_unit` (e.g. months; every time, exposure and hazard is in it) and
  `endpoint.time_breaks` 0 = b_0 < b_1 < ... < b_K: the cut points of the PWE model. Intervals are (b_{k-1}, b_k]; follow-up
  beyond b_K is censored at b_K. srEC is the exception: it passes each record's own follow-up to the package, whose event
  and censoring Cox models use all follow-up. Cut records would enter its censoring model as a block of tied
  censorings at b_K, which moves the covariate coefficients and the inverse-censoring weights before t*. Its estimate uses
  times up to t* only (codebase/methods/B10_srec/README.md).
- **The current trial comes as participant-level records** (`participant_level` is required for survival): columns id,
  source (current / historical), arm (treatment / control), time, event (1 = event, 0 = censored), optionally study and
  covariates. Each current arm also carries its summary `{n, events, max_followup, interval_events, interval_exposure}`
  (events and person-time at risk per interval). The Python gate checks the summary against the records (counts exactly,
  exposure to 1e-6 relative); the R engines read only the summaries.
- **Historical studies** come either as records (`format: participant_level`, rows with source = historical and their
  study id; their summaries are checked against them like the current arms) or as published per-interval events and
  exposure (`format: interval_summary`, e.g. a table reconstructed from Kaplan-Meier curves as in RN2020 Table 1).
- Helpers: `src/dynborrow/survival.py` (interval summaries from records, the checks, the default t\*, Kaplan-Meier,
  closed-form PWE survival and RMST for the synthetic truth).

## Estimand and priors

- Quantities: `rmst_control`, `rmst_treatment`, `rmst_difference` (treatment minus control), `survival_control`,
  `survival_treatment` (all at t\*) and `log_hr`. Every result carries a `survival` block: t\*, how it was chosen, the
  time unit and breaks, the log-HR label and the posterior survival curves (median and 95% band of S(t) on a grid).
- Priors are `{dist: gamma, shape, rate}` on every interval hazard. The treatment arm has its own hazards with the
  `treatment_prior` and the current treatment data only (conjugate), so the RMST difference does not assume
  proportional hazards. `control_vague_prior` is the no-borrowing prior and the vague end of the ENE scale. Example plans
  and the agent's defaults use Gamma(0.001, 0.001) for both: worth 0.001 events per interval; the rate is in exposure
  units and is negligible against any real exposure.
- **log_hr** (secondary, only computed when the plan lists it or a decision rule uses it): the marginal log hazard ratio
  of a proportional-hazards working model, treatment hazard = control hazard x exp(log_hr) in every interval, with the
  method's control prior on the control hazards and `estimand.log_hr_prior` (default N(0, 10^2), the authors' MAPSURV
  choice) on log_hr. For the conjugate methods, given log_hr the control hazards are Gamma, so its posterior is one
  dimensional: log p(beta | D) = log N(beta) + beta sum_k r_tk - sum_k (a_k + r_ck + r_tk) log(b_k + E_ck + e^beta E_tk),
  integrated on a grid: the density is log-concave, so its mode is the root of the analytic score (bracketed by
  expanding an interval until the score changes sign); the range mode +- 15 curvature SDs is widened until both ends are
  40 log units below the mode, and the trapezoid grid has at least 100 points per curvature SD (4001 to 200001 points);
  draws by inverse CDF. The Codex review cases (posterior far from an informative prior, a very wide prior with an interval
  without treatment exposure, a control prior that puts the mode at 34.5) are regression tests. SURV_EXNEX
  is different: it follows the paper's PH model (RN2020 eq. (12)), so the treatment arm is in the EXNEX fit, treatment
  hazard = control hazard x exp(log_hr), and RMST, survival and log HR of both arms all come from that one fit.
- Decision rules use the quantity names; `rmst_difference > 0` = the treatment arm lives longer up to t\*, `log_hr < 0` =
  lower hazard on treatment. `clinical_margin` is not used.

## Methods

- **Power prior (NO_BORROW a0 = 0, FULL_POOL a0 = 1, PP_FIXED)**: the Poisson likelihood of each historical interval
  (r_hk events in E_hk exposure) raised to a0 gives the control hazard prior Gamma(a + sum_h a0_h r_hk, b + sum_h a0_h E_hk);
  the current control adds (r_ck, E_ck). Draws of the hazards give RMST and S(t\*) per draw. Prior ESS = the sum of the
  Gamma shapes (`gamma_shape_events`, in events).
- **SURV_EXNEX** (RN2020 Sec. 2.5; review report §2): log hazards theta_jk; historical studies exchangeable,
  theta_jk ~ N(mu_k, tau_k^2), tau_k ~ HalfNormal(0.5); the mu_k linked over time as in RN2020 Appendix B (mu_1 ~ N(eta,
  tau_time^2), mu_k ~ N(mu_{k-1} + rho_{k-1}, w tau_time^2)); the current control exchangeable in interval k with prior
  probability `ex_probability` (default 0.5), otherwise N(`nex_mean`, `nex_sd`^2) (default: the MAP prior mean of the
  interval, sd 1 = about one event). One indicator per interval: it can stop borrowing in one interval only. It is not the
  global robust MAP of the binary and continuous RMAP (one weight for the whole curve; the review §3.6 compares the two);
  only the per-interval version is offered. `ex_probability = 1` is the exchangeable MAP / MAC analysis (checklist A5
  survival). Hyperpriors (SURV_EXNEX 2.1; defaults: eta ~ N(log(pooled historical events / exposure), 1), the paper's
  analysis prior, RN2020 Sec. 3.1 (ii); rho ~ N(0, 1), tau_time ~ logN(log 0.25, 0.707293^2), w ~ U(0, 1)) serve fits 1-3;
  the STRAT reference (fit 4) uses the same except eta ~ N(0, 10^2) (Sec. 3.1 (iii)). With one historical study
  (SURV_EXNEX 2.2) there is no MAP prior and no fit 1: each interval's EX part is that study's own estimate
  N(log(r/E), 1/r) (0.5 events where it has none), the default NEX centre is the same estimate, and fits 2 and 3 use
  the EXNEX_ONE model (the EXNEX model without the hierarchy and time structure). An interval the study never reached
  has no EX part: NEX only (ex_probability 0 there, no exchangeability probability reported), and nex_mean must be
  given. The no-borrowing reference (fit 4) is then EXNEX_ONE with ex_probability 0, the current control alone under
  the same NEX prior, so that the borrowed events compare matched models.
  The four JAGS fits:
  1. MAP_PRIOR: the historical studies plus a study without data, for the MAP prior (the ENE and the default NEX centres);
  2. PH: EXNEX with the historical studies, the current control and the current treatment arm under proportional
     hazards (RN2020 eq. (12)): the hazard draws of both arms and the log HR behind every estimate;
  3. EXNEX: historical studies and the current control only: the posterior ENE (under PH the treatment arm also informs
     the control hazards, which is not borrowing, so it is left out of this comparison);
  4. STRAT: the current control alone with the same time structure (run twice as long, thinned by 2, because it mixes
     slowly where the current control has no events): the reference for the borrowed events.
  MCMC default 4 chains x (1000 adaptation, 4000 burn-in, n_draws / 4 kept); a warning when a fit's log hazards have
  Rhat > 1.05 or an effective sample size below 400. On the example (3 historical studies, 6 intervals) the engine takes
  about 90 s on a Rockfish core with log_hr; JAGS runs where `DYNBORROW_LOCAL_JAGS=1` (Rockfish, through the conda env
  RWD_survival), elsewhere the configuration routes to Rockfish.
- **What changed in Jiayue's code**: nothing in the four models or the fit, apart from an optional `treatment` argument of
  `fit_survival_borrowing()` (marked "dashboard:") that appends the proportional-hazards treatment block to the EX / EXNEX
  model. The dashboard passes internal study labels, so her CSV problem with "01" vs "1" (review §2.10 #1) cannot occur;
  the other interface points of §2.10 concern her JSON runner, which is not used.

## SURV_EXNEX against RN2020 (Fiocco data, `engines/tests/testthat/test-survival-exnex.R`)

The Fiocco data of RN2020 Table 1 (9 historical studies and the target, 12 intervals to 4 years; fixture
`fiocco_rn2020.json`, transcribed in Jiayue's package and checked against the journal table by the review) with the
paper's analysis settings (eta ~ N(-1.1711, 1), rho ~ N(0, 1), the NEX centres printed in Appendix B.3.2, nex_sd 1),
through `run_configuration`, 4 chains x 6,000 draws per fit, seed 7 (2026-10-27, Rockfish):

| Quantity | EX (ex_probability = 1) | EXNEX (0.5) | Review (long chains) | RN2020 journal |
|---|---|---|---|---|
| survival at 1 / 2 / 3 / 4 years, posterior median | 0.725 / 0.503 / 0.426 / 0.407 | 0.743 / 0.528 / 0.447 / 0.425 | EX 0.724 / 0.502 / 0.426 / 0.406; EXNEX 0.743 / 0.528 / 0.446 / 0.425 | EX 0.72 / 0.50 / 0.43 / 0.41; EXNEX 0.74 / 0.53 / 0.45 / 0.44 |
| median survival (years) | 2.02 (97.5% limit 3.20; the 2.5% limit is checked against 1.59 within 0.05) | 2.51 (2.5% limit checked against 1.68; 97.5% limit beyond 4 years) | EX 2.01 (1.59-3.18); EXNEX 2.50 (1.68-4.95) | EX 2.01 (1.59-3.19); EXNEX 2.51 (1.68-5.05) |
| prior ENE (analysis hyperpriors) | 62.6 (the MAP prior) | 27.8 (robust) | 63.5 / 28.1 | — |
| posterior ENE | 101.6 | 78.6 | 100.0 / 79.1 | 96 / 76 |
| STRAT posterior ENE (same hyperpriors) | 69.7 | 69.7 | 68.1 (STRAT's own eta ~ N(0, 10^2)) | — |
| borrowed events | 31.9 | 8.9 | — | — |

The posterior exchangeability probability of interval 4, where the target has no events and the history many, is 0.04
(review 0.04). The median survival is read off the curves the engine returns: S(t) decreases in every draw, so P(median
survival <= t) = P(S(t) <= 0.5) and the posterior median (2.5%, 97.5% quantiles) of the median survival time is where the
posterior median (2.5%, 97.5% bands) of S(t) crosses 0.5. The upper limits beyond 4 years need extrapolation, which the
dashboard does not do (review §2.9(c)).

**The prior ENE 58 of the paper needs long chains.** With the paper's MAP-derivation hyperpriors (eta ~ N(0, 10^2),
rho ~ N(0, 10^2)) the MAP prior has heavy tails and its ENE moves by 2-3 events between independent chains of
24,000-40,000 draws (56.8 and 61.1 seen on 2026-10-27); with the review's chain length (4 x 50,000 after 20,000 burn-in) it
is 58.6 (review 58.8, paper 58). RBesT 1.12.0 (the dashboard's) and 1.8.2 (the review's) give identical ENE on the same
draws. The review's stability check (58.6-59.1) drew 40,000-draw subsets of one long chain, which understates this
chain-to-chain variation. The test of that number uses the long chain; ENE values of the analysis hyperpriors (62.6, 27.8)
are steadier. A dashboard user who wants the ENE to the event should lengthen `mcmc`.

## Common currency (comparison block)

- **Prior ENE** (RN2020 Sec. 2.3): per interval the ELIR ESS of the effective control prior of the log hazard with one
  event as the unit (RBesT `ess(method = "elir", sigma = 1)`), summed over intervals. A Gamma(shape, rate) hazard prior has
  ELIR exactly `shape` (the information of the log hazard is rate e^theta, its prior mean is shape), so for the power
  prior family the ENE is the sum of the shapes. SURV_EXNEX: per interval a normal mixture is fitted to the MAP prior draws
  (RBesT `automixfit`) and robustified with the NEX component at weight 1 - ex_probability (RBesT `robustify(n = 1 /
  nex_sd^2, sigma = 1)`). It is reported as `prior_ess_elir` so that the run-level ESS position works for every endpoint.
- **Borrowed fraction**: (ENE - vague ENE) / (full-pooling ENE - vague ENE); full pooling = the vague shape plus every
  historical event in every interval. A common a0 is exactly the borrowed fraction.
- **Borrowed events**: posterior ENE minus the posterior ENE of the method's no-borrowing reference. Power-prior family:
  NO_BORROW's closed form (so borrowed events = a0 x historical events). SURV_EXNEX: STRAT, the current control alone with
  the same time structure and hyperpriors, as decided ("minus STRAT's"); its time structure alone is worth some events
  (Fiocco: STRAT 68.1 for 52 target events in the review), which this choice keeps out of the borrowed events.
- **Prior-predictive check**: the current control's total events X under the effective prior, X | hazards ~
  Poisson(sum_k lambda_k E_ck), by Monte Carlo; SURV_EXNEX draws the joint MAP prior (intervals are correlated through it).
- Caveats from the review §5.2: the summed ENE ignores the correlation between intervals, and it cannot tell
  interval-specific from global robustness (both give the same per-interval marginal priors). RBesT calls the EXNEX
  posterior multimodal, so its posterior ENE is a rough guide.

## Register, gates, agent

- NO_BORROW, FULL_POOL and PP_FIXED 1.1 -> 1.2 gain `survival` in `endpoints`; PP_FIXED has
  `params_schema_by_endpoint.survival` (a0, engine analytic). New entry SURV_EXNEX 1.0 (ready, survival only, review row
  A7; `data_requirements.time_intervals >= 2`, checked by the register's compatibility). Every other method refuses a
  survival dataset in the gate and in the R dispatcher; SURV_EXNEX refuses other endpoints.
- `estimand_endpoint_issues(plan, endpoint, dataset)` also checks that t\* lies within the last break and that t_star /
  log_hr_prior appear only in survival plans.
- Planning prompt planning-v0.8 (survival section: quantities, gamma priors, t\*, when to add log_hr, SURV_EXNEX is not
  the global robust MAP); `describe_dataset` gives events, exposure, the time breaks and the default t\*; the explanation
  prompt names the survival quantities, the ENE and the borrowed events, and the facts carry t\* and the per-interval
  exchangeability probabilities.

## Pages

- Data: tiles with events / patients and maximum follow-up per current arm, the historical events and exposure and the
  crude hazard ratio history / current control; Kaplan-Meier curves of the current arms and of historical record
  studies (the time breaks as dotted lines); the historical table with the format, events, exposure and crude hazard.
- Results: forest plots of the RMST difference and the control RMST (the synthetic truth when the run's t\* is the
  dataset's default), a card with the posterior survival curves of the control arm by method and the shared treatment
  arm, t\* and the log-HR label; the grid shows control RMST, RMST difference, prior ENE (borrowed) and borrowed events;
  the a0 slider works as for the other endpoints, and SURV_EXNEX's exchangeability probability has one too (one value
  for every interval; each value is a JAGS fit of about a minute, on Rockfish when the app runs on the Mac).

## Example

`examples/datasets/synthetic_survival_v1.json` (+ participants CSV), written by `scripts/make_examples.py` (survival section,
seed 4142): time breaks 0, 3, 6, 9, 12, 18, 24 months; control hazards 0.040, 0.050, 0.045, 0.040, 0.035, 0.030 per month;
HR 0.7 (proportional hazards, so the marginal and conditional log HR are both log 0.7); current trial 120 treatment and
60 control patients, entry over 10 months, analysis at month 22, dropout 0.01 per month, so the default t\* is the shorter
arm's maximum follow-up (21.76 months), below the last break; three historical control studies with hazards x 1.0 (H1,
150 patients, as records), x 1.1 (H2, 200) and x 0.9 (H3, 120) (both as per-interval summaries). The truth (RMST,
survival and log HR at the default t\*) is in closed form in `provenance.truth`. The example plan: NO_BORROW, FULL_POOL,
PP_FIXED a0 = 0.5 (with an a0 grid 0.25 / 0.75), SURV_EXNEX ex_probability 0.5, all six quantities, a rule
P(RMST difference > 0) > 0.975 and a report-only P(log HR < 0).

## Review before pushing (2026-10-27)

Four self-checks and four Codex rounds (GPT-6 astra, reasoning high). Self-checks: (1) the diff read line by line; (2)
regression: the old and new Python code on the three tracked example runs and the ten binary / continuous example datasets
(views, CSV table, anchor positions, comparison summary, explanation facts, result schema, describe_dataset, compatibility,
example plans, gates) give identical output apart from the register's own new text; R: the full testthat suite;
(3) prompts, register text and this document against the code and the measured numbers; (4) the suites on Rockfish on the
committed tree. Codex found, and the tests now cover: the log-HR grid could miss the posterior when an informative prior
conflicts with strong data, and overflowed with a very wide prior and an interval without treatment exposure (now: score
root, curvature scale, widened range); a one-interval result serialised the ENE vector as a number; Python accepted SURV_EXNEX
settings R rejects (vector lengths, discount order, thinning, too few draws, one interval; also in sensitivity grids); the
MCMC standard error of SURV_EXNEX treated correlated draws as independent; study ids such as "01" or "NA" were not kept
literally; the exposure tolerance was absolute at small scales; historical n was unchecked; asking for log_hr shifted the
conjugate RMST draws; vector-valued sensitivity values put commas into configuration ids (Slurm --export). Round 4: no
further substantive issues.

## Deferred (written down, not done)

- **PSKM** (psrwe, checklist B3, already validated): a covariate-aware route on records, frequentist; next in line.
- **Conditional (covariate-adjusted) HR** and any covariate model; median survival (needs extrapolation beyond the last
  break, review §2.9(c)).
- The other methods on survival (RMAP as a global robust MAP, test-then-pool, PSCL, PS-SAM): each needs its own
  formulation (SAM has the paper's exponential one and the discount prior bayesDP's, sections below; commensurate has
  COMMENSURATE_SURV). NPP was added on 2026-11-06 (Zhenyu Tan, reviewed 2026-11-10; section
  above). Survival offers only the per-interval robust version (SURV_EXNEX); a
  global rMAP (one weight for the whole curve) or an AFT rMAP comes later if it is needed.
- Operating characteristics for survival (`engines/R/80_simulate.R` is binary and continuous), with each method checked
  against its own matching truth; the default t\* rule then has to be fixed per replicate. Not as a
  study of its own: one simulation that controls the type I error across all methods, once the methods are done.
- ~~An LLM benchmark of the planning agent on survival requests~~: done 2026-10-28, `benchmark/requests_survival.yaml`
  (14 requests), 14/14 with planning-v0.8, and the explanation step on the example run (verified, 42 numbers); see
  docs/EVALUATION.md §3. (Before it, a two-request smoke on 2026-10-27.)
- Per-(method, endpoint) MCP tools. (The SURV_EXNEX ex_probability slider was added on 2026-11-10, see Pages.)
- Breaks are part of the dataset; choosing them (e.g. by event quantiles) is left to the analyst.

## A4 commensurate survival: COMMENSURATE_SURV 1.0, psborrow2 (development only)

`COMMENSURATE_SURV` is a separate registration from the binary and continuous `COMMENSURATE`. It wraps psborrow2's piecewise exponential commensurate model (`outcome_surv_pem` + `borrowing_hierarchical_commensurate`, CmdStan); the engine is `engines/R/31_engine_commensurate_survival.R`. It stays `validation_pending`, so it is not in the Studio's method list.

**Model.** On the dataset's time breaks:
- historical control, all studies pooled into one: log hazard per interval ~ N(0, 10²), independent over intervals;
- current control: log hazard per interval ~ N(historical log hazard of that interval, 1/τ), with one τ shared by every interval and no smoothing between intervals; τ ~ Gamma(0.001, 0.001);
- treatment: hazard = current control hazard × exp(β) in every interval (proportional hazards), β ~ the estimand's `log_hr_prior`, not borrowed.

RMST, survival and the log HR all come from this one fit. The plan's Gamma control and treatment priors are not used. No paper has exactly this model: Hobbs et al. (2013) give each interval its own τ, and Murray et al. (2014) share one τ but also smooth neighbouring intervals.

**Data handed to psborrow2.** The piecewise exponential likelihood depends only on each group's events and exposure per interval, and covariates are not used. Each group (historical pooled, current control, current treatment) is therefore passed as a few weighted records, using psborrow2's own likelihood weights, with exactly those totals. Working back from the last interval, the records that end in interval k get the smallest weight that works, W_k = max(r_k, R_k / len_k), where R_k is the exposure left after the follow-up passing through to later intervals. So the construction succeeds whenever any set of patients, even fractional, has these totals.

**psborrow2 0.0.5.1, pinned; three defects on this route, all worked around from the outside:**
1. The external flag is reversed: rows with ext = 1 are centred on the rows with the baseline prior. Historical rows are passed with ext = 0 and current rows with ext = 1.
2. The flag is read from a column named "ext", whatever `ext_flag_col` says. The column is named "ext".
3. A split row's exposure is computed from a column named "time", whatever `time_var` says. The column is named "time".

Before every fit, psborrow2's Stan data are checked against the dataset's totals per group and interval. Another psborrow2 version is refused. A test fails if upstream changes the flag direction.

**Refused:**
- a single interval (psborrow2 needs one cut point between 0 and the last break);
- no follow-up in the last interval in any arm (psborrow2 drops a cut point at or beyond the longest follow-up);
- interval summaries that no set of patients can have: an interval with less exposure than the follow-up passing through it, or with events but no exposure of its own. This applies to the historical studies, which are summed first, and to the current arms.
- a group (historical, current control or treatment) with no follow-up at all, 0 events and 0 exposure in every interval;
- `tau_fixed`, also when the engine is called directly (psborrow2 cannot fix τ, so it would otherwise be estimated silently);
- MCMC settings CmdStan 2.40 refuses: warmup below 1 (adaptation is always on) or adapt_delta outside [0.1, 1). The register and the engine check the same limits.

The first two are also checked at the gate (`survival_param_issues`); the third is checked when the engine runs.

**Not done:**
- covariates;
- one τ per interval;
- smoothing between intervals;
- fixing τ (`tau_fixed` is gone, because psborrow2 cannot fix τ);
- separate historical studies (they are summed).

**Checks** (`engines/tests/testthat/test-survival-commensurate.R`):
- The weighted records reproduce each group's events and exposure exactly.
- On two datasets, the wrapper agrees with the A4 prototype (`commensurate_survival_reference`: our own Stan program, same model, kept only as this reference) given the same data, intervals and priors. The datasets are one historical study in agreement with the current control, and two historical studies in conflict with it. Log HR and the three interval control log hazards agree within 2.6 combined MCSE.
- Under the default Gamma(0.001, 0.001), four datasets had 0, 0, 2 and 0 divergent transitions in 8,000 draws.
- The prototype's own checks against numerical integration and Gaussian quadrature are under `codebase/methods/A4_commensurate/runs/6` to `runs/10`.

## A3a empirical-Bayes power prior extension

The EB_PP survival engine (shelved: EB_PP 1.0 is continuous only, and the register lists no survival endpoint for it) uses Gamma-PWE hazards with study-specific Combined or common Pooled discounts estimated by current-control marginal likelihood. Inference conditions on fitted discounts. See `codebase/methods/A3a_eb_pp/runs/7` and `runs/8` for independent reference checks and operating characteristics. Log HR uses a separate proportional-hazards working model.

## A8c SAM prior: SAM 1.4, the paper's exponential model (ready)

`engines/R/39_engine_sam_survival.R`. Yang et al. (2023), Supporting Information Web Appendix D: one constant hazard per
arm over the whole follow-up, so the engine sums each arm's and each historical study's interval events and exposure up to
the last time break. Control prior w Gamma(a + r_h, b + E_h) + (1 - w) Gamma(a, b), Gamma(a, b) = `nf_prior` (default
Gamma(0.1, 0.1), the paper's example; the package's default Gamma(0.001, 0.001) is too flat: a weight lowered by a conflict
comes back in the posterior), historical studies added up (the paper has one; no MAP prior on survival). LRT weight with
delta on the hazard scale (events per unit of the dataset's time unit), required, no default; `prior_odds` as on the other
endpoints. The weight is computed in closed form and compared with `SAMprior::SAM_weight` (gammaMix) on every run. Posterior:
each component updated by (r_c, E_c), weights by the marginal likelihoods (the paper's printed weight formula has typos).
Treatment: Gamma(treatment_prior + r_t, E_t) on its one hazard. RMST and survival at t* come from the constant hazards; the
log HR is log(lambda_t / lambda_c) per draw, the model's own PH parameter, so P(RMST difference > 0) = P(log HR < 0).
Comparison block: the ENE of the mixture prior of the one control hazard (ELIR of the log hazard, one event per unit; a
single Gamma(a, b) gives a, as for the other rows), between the vague a and full pooling a + r_h; supplied by the engine.
The exponential model and the other rows' piecewise hazards answer RMST at t* with different models: when the hazard is not
constant over time the SAM row's control RMST differs from the no-borrowing row's even at weight 0. Compare-all leaves SAM
out on survival until delta is set; Studio asks for it like PSKM's tau. Not done: PWE version (the paper gives no formula),
MAP prior for several studies, Table S4.

## A8 elastic prior: ELASTIC_PRIOR 1.1, the paper's Appendix E model, step version (ready)

`engines/R/42_engine_elastic_survival.R`. Jiang, Nie & Yuan (2023), Supporting Information Appendix E (model) and F
(elastic function). Proportional hazards with a piecewise-constant baseline on the dataset's time breaks and one hazard
ratio; the control hazard of each interval gets Gamma(kappa + g D_hk, upsilon + g E_hk), Gamma(kappa, upsilon) =
`hazard_prior` (default Gamma(0.1, 0.1), the appendix's example); the hazard ratio gets `hr_prior` (default Gamma(0.01,
0.01), from Zhenyu's reproduction; the appendix gives none). Step g only: g = 1 when T <= t_q0, else 0 (the vague prior
alone). T = max(n_c, n_h)^(-1/4) x |log-rank Z| of the current control against the historical controls from the participant
records, follow-up cut at the last time break, so the historical study must be records. t_q0: the q0 quantile of T over
20,000 simulated agreeing current control arms (event times from the historical events / exposure per interval, censoring
from the Kaplan-Meier estimate of the current control's own censoring, historical records fixed; seed = the plan's). The
posterior needs no MCMC: the hazard ratio's marginal posterior is one-dimensional and log-concave, drawn by inverse CDF on a
grid (`log_hr_gamma_quadrature` with a Gamma prior on the hazard ratio), then each control hazard from its conditional Gamma;
treatment hazards are the control hazards times the hazard ratio, so RMST and survival at t* come from the PH model's draws.
`log_hr` is the model's own beta. Comparison block supplied by the engine, its no-borrowing end being the method's own vague
prior (so g = 0 borrows nothing). One historical study, no covariates, q0 required (compare-all and Studio ask for it).
Not done: the logistic g, several studies, covariates. The paper's survival table was matched only in part by Zhenyu's
script (codebase/methods/A8_elastic_prior/runs/3_survival_si_table1); this engine was not run against it.

## A11 discount prior: DISCOUNT_PRIOR 1.2, bayesDP 1.3.9 method = "fixed" (ready)

`engines/R/40_engine_discount_survival.R`. The paper has one sentence on survival; the method is bayesDP's
`bdpsurvival`, taken from 1.3.9 (the installed 1.3.8 counts the initial prior 1 + alpha times and has three errors in
method = "mc"; upstream issues 16 and 17). On the dataset's time intervals and per-interval summaries, historical studies
pooled (with a warning when there are several), control arm only. Comparison: per interval, separate Gamma posteriors of
the current and the historical control hazard under the plan's control vague prior; the interval log hazard differences
(historical minus current) averaged with weights 1 / (trigamma + trigamma); q = P(average > 0) by Monte Carlo
(number_mcmc, default 100,000; bayesDP's default 10,000), p_hat = 2 min(q, 1 - q); alpha = alpha_max W(p_hat) with the
register's discount function (Weibull 3 / 0.135 by default, as on the other endpoints). Control hazards Gamma(a + r_k +
alpha r0_k, b + E_k + alpha E0_k), the fixed power prior with a0 = alpha, so the comparison block is PP_FIXED's.
Treatment hazards from their own posteriors; RMST and survival at t* from these draws (an RMST difference whose two
RMSTs round to the same number, as with no events in either arm, is decided on the first-order term in the hazards).
Log HR: the platform's PH working model with this control prior (PP_FIXED's analytic engine with a0 = alpha), so the comparison page
means one thing by it; bayesDP's two-arm effect (interval log hazard ratios averaged with weights 1 / their variance
across draws, no PH model) is in conflict_diagnostics.bayesdp_log_hr. The draws come from bayesDP 1.3.9 itself (its internal posterior_survival for each arm, treatment first, on one row per
interval; bdp_survival_effect for its log HR); other bayesDP versions are refused. With number_mcmc = n_draws and
Gamma(0.1, 0.1) priors they equal the public bdpsurvival(method = 'fixed') on patient-level data draw for draw
(test-discount-survival.R); a larger n_draws raises number_mcmc. Defaults differ from bayesDP's: the platform's control
vague and treatment priors (Gamma(0.001, 0.001)) instead of a0 = b0 = 0.1, and the Weibull discount function instead of
identity. Not offered: method = "mc", treatment-arm borrowing, bayesDP's own cut points.

