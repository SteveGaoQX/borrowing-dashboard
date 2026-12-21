# Round 1 (2026-10-19) — what the code organisation turned up

Five Opus 5.5 agents (effort high) built `codebase/methods/<row>/` for the 24 rows kept in version one, each with a
smoke test run on this Mac (StevedeMBP, R 4.5.1). Their per-row reports are condensed here: corrections to the review
table, defects in upstream packages, open decisions, and the questions they asked. Statuses are in `CHECKLIST.csv`.

## Headline

| | rows |
|---|---|
| smoke test `ok` on this Mac | A1, A2, A3a, A3b (in-house), A4 (psBayesborrow definition), A5, A6, A7, A8c, A11, A14, B1, B2, B3, B4, B5 (glm path only), B6, B8, B9, B10 |
| `not_run` on this Mac, needs CmdStan (Rockfish or any computer with CmdStan) | A10 LEAP, A15 model averaging (hdbayes); the primary A4 engine and the Stan paths of B5 also need CmdStan |
| no implementation exists anywhere | A8 elastic prior, A8b calibrated power prior (Steve's preliminary Claude version is not on this MacBook: not found under ~/Documents/Codex) |

## Corrections to `stat_ai/borrowing_review/borrowing_methods_table.md` (to apply there)

- A3a: StudyPrior does **not** export `binom.Beta.EB` or `binom.MAP.EB` (commented out in NAMESPACE lines 8 and 10);
  `binom.PP.EB.Sep` lives in `R/binom.PP.EB.Sep.Mix.R`, and `R/binom.PP.EB.Sep.R` is entirely commented out.
- B1: beastt's survival model is not "WeibPH": it fits a separate Weibull per arm and reports S_T(t) − S_C(t); there
  is no proportional-hazards term.
- A5: `RE_MA_AD_Roever` is a robust MAP for trial-level event counts under competing constant hazards, not "log-HR
  random effects"; it cannot run as-is (Windows paths, data not in the repository, needs Stan) and does not close the
  survival gap.
- A14: only the arXiv main text of Viele 2014 uses an unscaled chi-square; the journal/PMC text scales it. The PMC main
  text has the SI Appendix C/D labels swapped.
- `PowerPriorEAP_Polak` is a propensity-score-weighted normalized power prior: belongs to B1 (secondary), not A1/A2.
- A8b: the table's "built on the normalized power prior" is misleading: the CPP's δ is a fixed function of the data, so
  the normalizing constant C(δ) never enters the posterior of θ (the A8b README says so).
- New on CRAN, not reviewed: `fdb` 0.2.2 (penalized-Cox frequentist borrowing, survival), `BDIB` 0.1.1 (SAM-type prior
  for longitudinal data).
- Versions moved since the review: RBesT 1.12.0 (table 1.11-0), psrwe 3.2-2 (snapshot 3.2: `psrwe_powerp` now reseeds the
  global RNG without restoring it, and `rwe_ana_bin`'s default starting prior changed from Beta(0.01, 0.01) to Beta(1, 1)),
  BayesPPDSurv 1.0.5 (table 1.0.4), BayesFBHborrow 2.0.19 (snapshot 2.0.14), historicalborrow 1.1.1.

## Defects found in upstream packages (not fixed; snapshots are read-only)

| Package | Defect | Where recorded |
|---|---|---|
| StudyPrior 0.0.16 | `binom.PP.EB` with a single current count and `mix = FALSE` fails ("subscript out of bounds"); `binom.PP.EB.Sep` always uses a Beta(1, 1) starting prior whatever prior is passed | methods/A3a_eb_pp/README.md |
| EBrmap 1.0 | NAMESPACE imports nothing, so `EB_rMAP()` fails unless dplyr and tibble are attached; the count / TTE branch builds the wrong vague prior unless its rate is 1 (Gamma(1, 2) becomes Gamma(2, 2)) | methods/A6_eb_rmap/README.md |
| psBayesborrow 1.1.0 | errors with no covariates (`y ~ 1`); 71–94 of 2000 divergent transitions on the smoke example; its tau is a standard deviation, not a precision | methods/A4_commensurate/README.md |
| exnexstan 0.1.0 | reported exchangeability probabilities swap the prior weights (`inst/stan/exnex.stan:42`), correct only at weight 0.5 — read from the code, not run (needs CmdStan) | methods/A7_bhm_exnex/README.md |
| SAMprior 3.0.0 `PS_prior` | builds Beta(x*, n* − x*) with no Beta(1, 1) base although the documentation says it is included; trims at fixed PS bounds [0.1, 0.9] (dropped 140 of 300 external controls in the example); matching caliper hard-coded at 0.2 | methods/B4_ps_sam/README.md |
| psrwe 3.2-2 | no-borrowing RMST SE about 1 % off the root-sum-of-squares of `survfit`'s per-arm SEs (0.6454 vs 0.6385); cause not investigated | methods/B3_pskm/README.md |
| ElasticIntegrative 1.0 | runs on control-only external data but does not fit test-then-pool: degenerate-propensity messages, comparability statistic ≈ 0 so it always pools, and it estimates an effect-modifier parameter, not a pooled control rate | methods/A14_test_then_pool/README.md |
| bhmbasket 1.1.0 | one exchangeability weight shared across all studies; cannot express the robust-MAP setup | methods/A7_bhm_exnex/README.md |

## Defects found in our own code (fixed the same day)

- `engines/R/14_engine_rmap.R`: read `map_mcmc$fit`, which RBesT leaves NULL, so `max_rhat` was always NA and the
  R-hat > 1.05 warning could never fire. Now reads `Rhat.max`. (A4–A15 agent)

## Paper-level issues worth an email or a note in the paper

- A3b Nikolakopoulos 2018, Table 1: reproduces only with n1 = 42 (text says 41 per group); its credible intervals use
  variance 1/(γ n0 + n1), not the 2/(γ n0 + n1) of eq. 12. The Biometrics R supplement was retrieved 2026-10-19; the
  authors' `find.S` gives z = 0.3315 where the paper prints 0.326 (to trace).
- A3a Gravestock & Held 2019, Table 1: the arXiv table has the mortality rows swapped; the journal Table 1 (retrieved
  2026-10-19) matches StudyPrior without any swap. Resolved.
- A8 Jiang et al. 2023: eq. (1) with g → 0 gives Beta(0, 0), not the vague prior the text claims; the simulations'
  Beta(α0, β0), number of calibration replicates and survival censoring mechanism are not stated.
- A8b Pan, Yuan & Xia 2017: the binary γ scale is ambiguous (γ_c = 0 impossible as a ratio; 0.223 = log 1.25); a quick
  recalibration gave b between 9.3 and 17.4 where the paper has b ≈ 6.2, so Table 1 is not a validation target yet.
  Strictly the CPP is a fixed-exponent power prior; the normalizing-constant discussion concerns the random-δ comparator.
- A14 Viele 2014: the engine reproduces the pooling region (109–149 responses) only with `test = "fisher"`; its default
  chi-square gives 111–148.
- A15: stacking weights are not identified on a single binary arm (objective flat to 1.3e-5 while weights differ by
  0.24); compare the stacked posterior, not the weights.

## Decisions taken when consolidating (Steve to confirm or overrule)

1. `confirm_status` = "codebase confirmed" means the *chosen* code ran here, including in-house code (A3b, A14, B9) and an
   alternate definition (A4 via psBayesborrow). The README of each such row says what ran; the primary engines that
   need CmdStan are listed as TODO. Yao's column is about the code existing and running, not about which definition.
2. `simulation_validation_status` (revised 2026-10-19 evening, after the audit of Steve's own research code): `validated` = every endpoint that has code anywhere has a documented check: (a) the engines test-suite against a closed form, a second implementation or a published example; (b) the official package (the method authors' or the reference implementation) called in the standard way in one of our completed studies (WOW, T-RECS, multi_type); or (c) an in-house implementation checked against an independent implementation, the authors' code, a closed form or a published table, with the numbers recorded in the repository (smoke_result.json, MDS-1, own_projects/evidence). `partially validated` = true for some of those endpoints only; `not validated` = none (agreement between implementations without a reference, or runs without a check, do not count). Endpoints with no code anywhere are gaps, not validation failures. Round 2 turns every check into a re-runnable `runs/<k>/` folder (Yao's task 4).
3. A8 / A8b keep `codebase_links` empty; related-but-different code (the-code-of-ECP README, NAPrior's elastic NAP) is
   listed in the README only.
4. Count endpoint is not in scope for version one (binary first, then continuous; survival where code exists).
5. A14's engine default stays chi-square (as registered and tested); Fisher reproduces Viele and is available via
   `test = "fisher"`. Changing the default is a register decision.
6. A15 stays one folder until the row split (hdbayes ensemble vs Schwartz SPx) is agreed.
7. Hyperparameters follow the paper; where the paper is silent the
   agent will tune them later.
   Package defects are recorded in the row README. Whether to fix one in a vendored snapshot or work around it in our
   adapter is decided case by case for each defect (Steve, 2026-12-20: "我觉得这个得 case by case 分析").
8. **A16 ABB stays parked.**
9. **A8 elastic prior is assigned by Prof. Xu to an undergraduate** (Steve, 2026-10-19; the assignment is in email). The
   A8 folder's README is the specification for that student; our side does not implement it.
10. Smoke tests may read `stat_ai/master_dataset` (MDS-1) when present and skip that part otherwise; the skip is logged
   in smoke_result.json. On Rockfish the MDS-1 reference files are not present unless copied.

## Questions for Steve / the group

- A4 / B6: `chosen` = the platform's primary engine (A4, in-house Stan, confirmed on Rockfish + CI) or the code that runs on
  the Mac (B6, psBayesborrow)? Tonight's rule: the primary engine where one is registered, otherwise the code that runs
  here; A4's confirm_summary now names the Rockfish job.

- (resolved) A6 EB-rMAP γ: the paper uses 0.80 for binary (Table 3) and 0.75 for time-to-event (Table 4).
- A7 EXNEX: keep OncoBayes2 (needs a dose term set to zero) or wrap a corrected copy of the small exnexstan model on
  Rockfish?

## B5–B10 (hybrid-control rows)

- **B5 case-weighted power prior runs without Stan**: the headline estimator is plain R (`ks::kde` weights + weighted
  Poisson glm); only the two commensurate comparators need CmdStan (Rockfish). The journal-supplement code
  (2023-12-31) is newer than the GitHub snapshot and was copied into `methods/B5_case_weighted_pp/code/`; `hesim`,
  `nleqslv` (+ flexsurv, lsoda, mstate, muhaz, rstpm2) were installed as CRAN binaries. `com_a0.stan` needs migration
  to the current array syntax before the case-weighted commensurate variant can run.
- **B6** is already registered as `PS_COMMENSURATE` (implementation_needed). psBayesborrow (matching, tau = SD) runs
  here; psborrow2 (weights, tau = precision) needs CmdStan; they are different models.
- **B10**: the installed SelectiveIntegrative 2.0 comes from Gaochenyin/SelectiveIntegrative (head `c126485d`,
  installed 2025-07-21) and sits in the **system** R library, not `codebase/.library`; it includes `srEC_Surv`, so the
  survival code exists (a local copy was in `stat_ai/workspace 2/RDB_008_…`, now in `methods/B10_srec/code/`). The 0.5
  snapshot agrees with 2.0 to 1e-15 on the continuous example. `srEC_Surv` returns no standard error (bootstrap needed).
  `sources.md` line 55 wrongly says the two SelectiveIntegrative repositories are the same.
- **B9** (update 2026-12-18: Steve chose the Cox version only; `run_M6_TAN.R` was removed from the repo, the original
  stays in `stat_ai/master_dataset/reference/`): no authors' code; the chosen code is the closed-form exponential two-step in MDS-1 `run_M6_TAN.R` plus the
  Cox version `TAN_method.R` (copied into `methods/B9_tan_two_step/code/`). The "validated on Rockfish 2026-09-15"
  statement in the review table could not be matched to any script or output on this Mac (the StatsBench RDB_006 run
  used a wrong baseline hazard); the paper's power 0.885 / type I 0.097 anchors have not been reproduced here.
  Steve (2026-10-19): the implementation is complete and has been the Tan comparator of his own case-weighted power
  prior paper (RWD_survival project, simulations on Rockfish) from the start — status stays **validated**; reproducing
  the paper's own anchors is an optional extra (T3-8).
- **B8 borrowr defects**: `bayesian_lm` errors when an external source has only control patients; BART errors with one
  covariate and a controls-only source; every BART fit prints "subscript out of bounds" warnings from compiled code.
  B8 is continuous-only; whether it stays in version one while A12 (MEM) is parked is Steve's call.
- Versions: BayesFBHborrow 2.0.20 on CRAN vs 2.0.19 installed vs 2.0.14 snapshot; `ks` 1.15.1 from the system library.
- TODO: clone + snapshot Gaochenyin/SelectiveIntegrative and jeffrey-boatman/asymmetric-borrowing-simulation; extend
  `scripts/vendor_packages.py` to journal-supplement archives (B5); Rockfish: B5 Stan comparators, psborrow2 route for
  B6 with one aligned psBayesborrow comparison, B9 paper-anchor reproduction (T3-8).

## Consolidation rules added after the reports

- `local_status = saved` also covers code copied into `methods/<row>/code/` with a SOURCE note (B5, B9, B10), not only
  `codebase/packages/` and `engines/`. `codebase/README.md` says so now.
- A smoke test counts as `codebase confirmed` when the chosen (main) code ran here even if optional comparators need
  Rockfish (B5), consistent with decision 1 above.

## 2026-10-20 — Steve's answers and the second pass over his own code

Decisions recorded here (no record of Steve's own words for them): the validation rule above is used; B12 PIP is
reopened as a kept row (WOW uses it); this work stays within the stat_ai / borrowing-platform scope — no recommendations
about Steve's papers (WOW, T-RECS). Asked on 2026-12-20 whether he had accepted the validation rule, Steve said:
「我觉得如果我真的仔细的看了一下，然后我把那些所有呃需要我决定的，我已经决定好了，那就过了呀，不要再不要再反复的那种审核。」

Checks run this morning (numbers recorded in each folder):

- **A6 EB-rMAP** (`methods/A6_eb_rmap/compare_steve_vs_authors.R`): Steve's WOW `EB_rMAP()` is the authors' `EBrmap::EB_rMAP()`
  with two edits (`class(...)[1]` for `[3]`; in the normal branch `preddist(..., sigma = vague SD)` for `sigma(rmap)`). Binary
  weights identical to the authors' (max difference 0 over y = 0..30). Continuous identical when the vague SD equals the data
  sigma; with vague SD 10 and sigma 3 the weights differ by up to 0.64 (mean robust weight 0.594 vs 0.769).
- **B12 PIP** (`methods/B12_pip/smoke_test.R`): exact references (beta-binomial mixture; normal mixture CDF, equal to the
  authors' closed form in `priorconflictcheck.R` to 1e-14). Normal: the WOW Monte Carlo rule agrees with the exact rule.
  Binary: under conflict (24/30 vs 20/80) the Monte Carlo p-value (S = 2000) with first-passing selection picks psi 0.16
  (median over 20 seeds) where the exact rule gives 0.24, i.e. more borrowing.
- **B3 PSKM** (`methods/B3_pskm/compare_pskm_vs_psrwe.R`): Steve's T-RECS `PSKM.R` equals `psrwe_survrmst` to 5.6e-16 on 18
  simulated data sets.
- **Rockfish search** of every project: PS-SAM (B4) ran in RWD_lang exp 26/27 (SAMprior, continuous, 1000 seeds x 8 cells);
  psrwe PSCL continuous (B2) ran in RWD_lang exp 16–27; RWD_lang also has a two-group BHM (A7), a continuous case-weighted
  power prior (B5 variant), a continuous srEC copy and Golchi covariate-similarity weights (no checklist row); RWD_two_steps
  (2024) has a PWE power prior with a data-derived weight (A1, survival). **B1 was never run** (psrwe_powerp never called).
  Multi-study MAP exists only in the MDS-1 prefit (stat_ai/master_dataset). BayesPPD was never called on Rockfish; a Posit
  Cloud project from the WOW period may hold a run (projects there need an OS upgrade before they open; not opened beyond one).

Status changes: B2, B3, B4 -> validated; A6 -> partially validated; B12 reopened as partially validated.

Power-prior search (afternoon; Steve remembered running BayesPPD for WOW): no run exists in any place checked.

- **Posit Cloud** "Power table follow SAM binary" (Historical data space, opened with Steve's approval; Posit upgraded the
  project's OS and its package reinstall succeeded): the same repository as Rockfish Incorp_His (github
  SteveGaoQX/Incorporate_Hist_Data_WAIC; its history starts 2025-06-10, after the calls were commented out).
  `library(BayesPPD)` is in 13 scripts; both `two.grp.random.a0(data.type = "Bernoulli", ...)` call sites
  (check_code "... every time 4.11.R":330 and "... once 11.26.R":323) are commented out; the saved results are only
  eta_*.RDS and t_c_diff_*.RData; the restored session's last power table has EB, gated EB, gated Mix50, gated SAM, Mix50,
  no-borrow and SAM columns and no power prior.
- **MacBook research folders** (`~/Documents/Study/JHU/Research`): three scripts load BayesPPD and never call it; there is
  no call in 1,325 R/Rmd files, in 105 non-empty R histories (this tree and `~/Documents/Codex`) or in the WOW revision
  `project.zip`. The WAIC-gated paper folder "reference calibrated power" holds the simulation code behind Hupf et al.
  2021 (Stat Med, doi 10.1002/sim.8970, BaSe-MAP): a fixed power prior in JAGS (alpha 0.1) and a correctly normalised
  binary NPP ("modified power prior", a0 ~ Beta(1,1), Metropolis). It was never run there (empty history, no outputs) and
  is not copied.
- **April 2024 Posit project** "theta_ctr VS power(fix theta_h, theta_t - theta_ctr =0.1) Calibrate differently" (created
  2024-04-11, opened with Steve's approval; OS upgraded): `library(BayesPPD)` in 7 scripts and the same
  `two.grp.random.a0(data.type = "Bernoulli", ...)` call commented out at 6 sites; nothing in the project's R history. The
  saved results are uncompressed `save()` files: the three April 2024 ones contain no PPD or power-prior names; the two
  December 2023 workspaces ("nh = 300 / 600 result.Rdata") store power for NP, MH, Mix50, Mix100, SAM and the
  gated variants, and `power_matrix_PPD` is NULL there, i.e. the slot was initialised and never filled.
- **Not opened:** the November-December 2023 Posit projects. Each would need an OS upgrade, and the December 2023
  workspaces above already show the PPD slot empty.

A2 `own_project_use` now lists all four places with verdict "not run"; no status changed.
