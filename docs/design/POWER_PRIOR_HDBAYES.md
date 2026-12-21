# Power priors through hdbayes (PP_FIXED 3.0, NPP 3.0, NO_BORROW and FULL_POOL 2.0; binary and continuous)

PP_FIXED and NPP on binary and continuous endpoints fit hdbayes' regression power priors by default (Steve, 2026-12-20;
method cards items 23, 24, 35, 36), and so do the anchors NO_BORROW and FULL_POOL, as the a0 = 0 / 1 ends of the same
model (item 38). Engine: `engines/R/35_engine_power_prior_hdbayes.R`; tests:
`engines/tests/testthat/test-power-prior-hdbayes.R`; comparison with the earlier engines:
`engines/exec/compare_power_prior_hdbayes.R`. Survival: `docs/design/SURVIVAL_ENDPOINT.md`.

## Model

One row per patient, current trial first, then each historical study as its own data set. Linear predictor: intercept
+ beta x treatment + covariate slopes x covariates. External rows are controls (treatment = 0), so only the control is
borrowed: only the current trial has treated patients, but the intercept, the slopes and (continuous) the variance are
shared by current and external patients, so the external data also move the treatment coefficient through them.

| | PP_FIXED (`glm.pp`) | NPP binary (`glm.npp`) | NPP continuous (`lm.npp`) |
|---|---|---|---|
| Model | logistic; normal, one variance for all patients, estimated | logistic | normal, one variance for all patients, estimated |
| Discount | fixed a0_h, one per historical study (a scalar applies to all) | a0_h ~ Beta(a, b), one per study, independent | a0_h ~ Beta(a, b), one per study, independent |
| Normalizing constant | not needed (a0 fixed) | log C_h(a0) by bridge sampling on an a0 grid, interpolated | exact (normal-inverse-gamma given a0) |

NO_BORROW is hdbayes `glm.post` on the current trial's rows (the model and priors of PP_FIXED at a0 = 0; it also runs
with no historical study); FULL_POOL is `glm.pp` with a0 = 1 for every study. Both fit the covariates as PP_FIXED does
(`adjust`).

Binary NPP's log C_h(a0). For each historical study, `glm_npp_prior` is sampled at every a0 of a common grid (26
values from 0 to 1, `NPP_SURVIVAL_A0_GRID`) and `bridgesampling::bridge_sampler` gives log C_h(a0) with the log density
of hdbayes' `glm.npp.lognc` (a0 x the study's logistic log likelihood + the initial prior); log C_h(0) = 0. The treatment
column is left out of the history's design, since every external patient is a control and its prior integrates to 1.
`glm_npp_posterior` then interpolates log C_h linearly. As in hdbayes (`glm.npp`'s `lognc` has one column per
historical data set, each from that data set alone) and in `lm.npp`, every study's power prior is normalized on its own:
with several studies sharing the coefficients, the product of the C_h(a0_h) is not the normalizer of their joint power
prior, so the a0's prior before the current data is the stated Beta only with one study (two identical 30/100 studies
under Beta(1, 1): prior mean of a0 about 0.56 rather than 0.5). We follow hdbayes' definition. Where the a0 posterior sits between grid values whose
interpolation error is large, the grid is refined there (the survival rule, up to 4 rounds) and the fit repeated. log C
is cached by its inputs (in memory and under the CmdStan cache folder) together with each grid fit's Rhat, bulk ESS,
divergent transitions and treedepth hits, so a second fit on the same external data takes about 2 s and reports the
same diagnostics. Warnings: the grid still unresolved after 4 rounds (it starts with "results not reliable": the
numbers are returned, and the Studio fails the sampling-convergence check, so the rule outcome is "discuss", not
"holds"), a log C fit with bulk ESS below 1,000, Rhat above 1.1, divergent transitions or treedepth hits. Survival
NPP (pwe.npp) keeps and reports the same grid-fit diagnostics and warnings. Binary NPP's settings of another engine
(`grid_size`, `a0_grid`, `mcmc`) are refused before anything runs (the gate and the planning tools) and again where the
R dispatcher runs the configuration, so a direct run or a replayed envelope cannot drop them. Stan data vectors are 1-d arrays, so a study of one patient, or one study, keeps its vector shape
also when hdbayes' precompiled programs are used (they are loaded with their source, so cmdstanr knows the types).

Rows. With participant-level records and `adjust` true (the default) the records and their covariates are fitted;
otherwise rows are rebuilt from the summary data without covariates: binary, one row per patient from the counts;
continuous, pseudo-patients with each arm's and each study's exact mean and sd, whose likelihood equals the patients'
own (`patient_frame(..., by_study = TRUE)`, `05_wrapper_helpers.R`).

Priors (hdbayes' defaults unless stated):

- Binary: intercept ~ N(0, 1.8^2) on the logit scale (`PP_BINARY_INTERCEPT_SD`), close to Beta(1, 1) on the control
  rate (a logit-normal with sd 1.8 is nearly flat on (0, 1)); treatment and slopes N(0, 10^2). With 0 events in 30
  controls the control rate's posterior mean is about 0.03 (Beta(1, 1): 1/32), where N(0, 10^2) on the intercept would
  put it near 0.
- Continuous, fitted on y / sigma_ref (sigma_ref = the current-control sd) and scaled back, so the defaults are
  unit-free. Intercept: the plan's `control_vague_prior` N(m, s^2), divided by sigma_ref (hdbayes' own N(0, 10^2) centred at
  0 would be a real statement in outcome units). Treatment and slopes N(0, 10^2) on that scale. glm.pp: variance ~
  half-normal(0, 10^2) in units of sigma_ref^2. lm.npp: coefficients given the variance ~ N(mean, variance x sd^2),
  variance ~ inverse-gamma(2.1, 1.1) in units of sigma_ref^2.
- Covariates enter centred and divided by their sd over the records used: slope priors are per covariate sd, and the
  intercept is the control value at the covariate means.

Outputs, as COMMENSURATE 2.0: p_control, p_treatment and the risk difference (binary) or the control and treatment means
and their difference (continuous) by g-computation over all current-trial participants, draw by draw (without covariates
plogis(intercept), plogis(intercept + beta), or intercept and intercept + beta); decision probabilities with chain-based
MCSE; Rhat, ESS, divergent transitions and treedepth hits as diagnostics and warnings; CmdStan CSV files removed after
reading. Conflict diagnostics list a0 by study (NPP: posterior mean, median and sd), the outcome sd posterior median,
the rows used and the covariates.

Prior ESS: `a0_weighted_external_n`, the external controls counted at their study's a0 (PP_FIXED sum a0_h n_h; NPP sum
E[a0_h | data] n_h, a plug-in summary). The initial prior is not counted. With covariates the external patients also inform
the slopes, so this counts patients, not information about the control alone; the note says so. The cross-method
comparison block has no ELIR ESS for these engines (the prior on the control is not a Beta or a normal), so the Studio's
compare table shows a dash, as for COMMENSURATE. The same holds for the hdbayes anchors: NO_BORROW reports 0 external
patients and FULL_POOL all of them, and the anchor position of a borrowing result (`compare.py`, which places its ESS
between the anchors') is left empty where an anchor has no ELIR ESS.

## Why hdbayes and not psborrow2

- hdbayes gives every historical study its own a0 (`a0.vals` / one a0_h per study); psborrow2 has one `power_par` for all.
- hdbayes has the fixed, normalized and no-borrowing power priors in one package with one set of default priors;
  psborrow2 has no normalized power prior.
- hdbayes comes from Ibrahim's group, who introduced the power prior.

## Engines and versions

| Method, endpoint | Default | Reference engines (tests, benchmarks) |
|---|---|---|
| NO_BORROW, FULL_POOL binary and continuous | hdbayes (glm.post; glm.pp at a0 = 1) | analytic (closed form, no covariates) |
| NO_BORROW, FULL_POOL survival | hdbayes (pwe.post; pwe.pp at a0 = 1) | analytic |
| PP_FIXED binary | hdbayes | analytic (closed-form Beta), BayesPPD (cross-check) |
| PP_FIXED continuous | hdbayes | analytic (arm sds known) |
| PP_FIXED survival | hdbayes (pwe.pp; docs/design/SURVIVAL_ENDPOINT.md) | analytic |
| NPP binary | hdbayes (glm.npp) | quadrature (one common a0, Beta initial prior) |
| NPP continuous | hdbayes | quadrature (arm sds known, one common a0) |
| NPP survival | hdbayes (pwe.npp; docs/design/SURVIVAL_ENDPOINT.md) | quadrature |

Versions: PP_FIXED 3.0, NPP 3.0, NO_BORROW 2.0, FULL_POOL 2.0. The runner refuses a saved analysis whose numbers the
current default would change and says how to reproduce it: PP_FIXED 1.x and continuous / survival NPP 1.x (commit
cbc8de3); binary PP_FIXED 2.x on hdbayes (the intercept prior), binary NPP 1.x / 2.x and NO_BORROW / FULL_POOL 1.x that
name no engine (commit 64e257f9). Naming the reference engine runs the earlier model.

Approved plans record what they run. Where a plan is drafted for review (`example_plan`, `comparison_plan`, the
planning agent's draft and a reloaded plan in the workflow), `register.pin_plan` writes into every configuration its
`method_version` and, when the method's parameter schema for the endpoint has an engine, that engine (the default
unless one was named). Both are inside the plan hash the analyst approves. At run time the gate
(`runner.approval_issues`) refuses a configuration approved under another major version ("draft the plan again and
approve it"), and a configuration from a plan approved before pinning (no `method_version`) that leaves to its default a
parameter whose default changed on this endpoint, as listed in the register's `default_changes` (PP_FIXED, NO_BORROW,
FULL_POOL and NPP: engine, on binary, continuous and survival). Naming the engine in such a configuration, or
approving the plan again, settles it; an older plan is never silently run with the new default. This is the rule for
every such plan (decided, not an option): no silent migration to the 1.x engine either. The saved example run
`examples/runs/synthetic_concordant_v1/plan.json` is such a plan: it is refused until approved again. Benchmark and
simulation inputs write the reference engines out (PP_FIXED and the anchors analytic, NPP quadrature): `make_oc_grid.py`,
`make_oc_grid_continuous.py`, `run_oc_demo.py`, `run_oc_ps_sam.py`, the covariate calibration scripts,
`smoke_track_p.py`, `track_s_binary.py` and the stored specs in `examples/oc_full/specs`, `specs_smoke` and
`examples/oc_demo`, so their results stay comparable with the stored ones.

Covariates in the screening, the Studio and the planning tools: PP_FIXED, NPP, NO_BORROW and FULL_POOL have optional
covariates on every endpoint; the register's `participant_level` per endpoint is `optional`
(`Method.participant_level(endpoint)`). One rule, `screening.covariates_possible(method_id, dataset,
params)`, says whether they can fit them on a dataset: covariate columns in the records, engine hdbayes (the reference
engines use none), and records the engine can use (survival: every external study participant-level; binary and
continuous: a study column when several historical studies can get different discounts, i.e. NPP or PP_FIXED with
different a0 values, since without one the engine falls back to the summary data). Where it holds, the analyst's
covariate answer reaches them as `adjust` (the anchors too, which every run includes) and their labels follow the
answer. A stored result counts as adjusted only
when the engine it used is hdbayes and it lists fitted covariates (`screening._row_uses_covariates`). The default engine shown (and whether a fit runs on the cluster) is read from the register's parameter schema for
the endpoint (`studio_support._default_engine`).

Run time: about 0.5 to 1.5 s per PP_FIXED or anchor fit on the Mac mini (4 chains x 2,000 draws after 1,000 warmup),
no divergent transitions and Rhat about 1.001 on every comparison dataset below. Binary NPP: the first fit on an external
data set computes log C per study (one study 17 to 29 s, three studies about 50 s, eight about 275 s); later fits reuse
it.

## Corner cases (fixed here)

- `lm.npp` stops when a design column is zero in a historical data set ("Variable 'hist_mle' has NA values"); the
  treatment flag always is. The engine builds lm.npp's Stan data itself (`npp_lm_standat`) with the aliased coefficients
  set to 0: the program uses the history only through X0'X0, X0'y0, y0'y0 and n0, and that solution solves the normal
  equations X0'X0 b = X0'y0, so the model is the same (tested).
- `lm.npp` with one historical study: cmdstanr writes the length-1 vectors as scalars and CmdStan refuses them
  ("mismatch in number dimensions ... n0s"); this happens in `hdbayes::lm.npp` itself. Length-K vectors are written as
  1-d arrays.
- Records without a study column and several historical studies: the studies cannot each get their own a0, so with
  differing a0 values or NPP the summary data are used, with a warning; one common a0 uses the records as one data set.
- A historical study with no rows in the records drops out of the fit; its a0 entries are reported as missing.
- sigma_ref is the current-control sd, falling back to the current-trial sd and then 1 when it is 0 or missing.
- A covariate with one value in every record used is refused with a message (its slope cannot be estimated).
- PP_FIXED with covariates: the covariates are centred and scaled over the current trial and the studies with a0 > 0
  only, so a study with a0 = 0 changes nothing (the same fit as leaving it out, also when its covariates are shifted);
  its likelihood to the power 0 already contributes nothing.
- hdbayes installed as a binary (no CmdStan at install) has no executables: the engine compiles hdbayes' own .stan file
  once into the shared CmdStan cache under its lock (`pp_hdbayes_model`), instead of instantiate's compile into the
  package folder, which may not be writable and is unlocked.
- A dataset with an arm or study of fewer than 2 patients cannot be rebuilt as pseudo-patients from summary data
  (continuous); the error says so.

## Comparison with the earlier engines

`engines/exec/compare_power_prior_hdbayes.R`, seed 2026, the engines' default settings, a0 = 0.5 for PP_FIXED, a0 ~
Beta(1, 1) for NPP, binary intercept N(0, 1.8^2). Binary datasets are the repo examples (Beta(1, 1) plan priors); continuous: four synthetic cases
built in the script (current control 30 at mean 10.4, sd 4.2; treatment 60 at 12.5, sd 4.5; `two_studies` 100 at 10 sd
4 and 80 at 11 sd 5; `conflict` 100 at 16 and 80 at 15, sd 4; `unequal_sd` 200 at 10.4 sd 8.4; `one_study` 150 at 11 sd
4.2) and two repo examples, with the plans' flat priors N(0, (100 sigma_ref)^2). Each cell: posterior mean (sd).

PP_FIXED, binary:

| Dataset | Engine | p_control | p_treatment | Risk difference |
|---|---|---|---|---|
| synthetic_concordant_v1 | analytic | 0.308 (0.034) | 0.387 (0.061) | 0.080 (0.070) |
| | hdbayes | 0.306 (0.035) | 0.385 (0.064) | 0.078 (0.072) |
| synthetic_conflict_v1 | analytic | 0.442 (0.037) | 0.306 (0.058) | -0.136 (0.069) |
| | hdbayes | 0.443 (0.037) | 0.301 (0.059) | -0.142 (0.069) |
| rbest_as_placebo | analytic | 0.248 (0.026) | 0.577 (0.095) | 0.329 (0.099) |
| | hdbayes | 0.248 (0.026) | 0.585 (0.100) | 0.338 (0.103) |
| synthetic_pscl_imbalanced_v1 | analytic | 0.441 (0.035) | 0.549 (0.049) | 0.108 (0.060) |
| | hdbayes, covariates | 0.398 (0.034) | 0.558 (0.045) | 0.161 (0.056) |
| | hdbayes, adjust false | 0.441 (0.035) | 0.551 (0.050) | 0.110 (0.061) |
| synthetic_concordant_v1, a0 = 0.2 / 0.5 / 0.8 | analytic | 0.309 (0.034) | 0.387 (0.061) | 0.078 (0.070) |
| | hdbayes | 0.309 (0.034) | 0.384 (0.062) | 0.075 (0.070) |

NPP, binary (quadrature: one common a0; hdbayes: one a0 per study, posterior means):

| Dataset | Engine | a0 | p_control | p_treatment | Risk difference |
|---|---|---|---|---|---|
| synthetic_concordant_v1 | quadrature | 0.528 | 0.310 (0.039) | 0.387 (0.061) | 0.077 (0.073) |
| | hdbayes | 0.578 / 0.577 / 0.575 | 0.306 (0.033) | 0.384 (0.063) | 0.078 (0.071) |
| synthetic_conflict_v1 | quadrature | 0.409 | 0.414 (0.066) | 0.306 (0.058) | -0.107 (0.088) |
| | hdbayes | 0.564 / 0.520 / 0.568 | 0.442 (0.040) | 0.300 (0.058) | -0.142 (0.071) |
| rbest_as_placebo | quadrature | 0.508 | 0.248 (0.037) | 0.577 (0.095) | 0.329 (0.102) |
| | hdbayes | 0.29 to 0.58 (8 studies) | 0.256 (0.030) | 0.582 (0.098) | 0.327 (0.103) |
| synthetic_pscl_imbalanced_v1 | quadrature | 0.541 | 0.441 (0.037) | 0.549 (0.049) | 0.108 (0.062) |
| | hdbayes, covariates | 0.593 | 0.399 (0.033) | 0.559 (0.045) | 0.160 (0.056) |
| | hdbayes, adjust false | 0.546 | 0.441 (0.037) | 0.549 (0.049) | 0.109 (0.062) |

PP_FIXED, continuous (hdbayes also reports the common outcome sd, posterior median):

| Dataset | Engine | Control mean | Treatment mean | Mean difference | Outcome sd |
|---|---|---|---|---|---|
| two_studies | analytic | 10.35 (0.39) | 12.50 (0.58) | 2.15 (0.70) | |
| | hdbayes | 10.44 (0.41) | 12.50 (0.58) | 2.06 (0.71) | 4.48 |
| conflict | analytic | 14.36 (0.37) | 12.50 (0.58) | -1.86 (0.69) | |
| | hdbayes | 14.27 (0.43) | 12.49 (0.59) | -1.78 (0.73) | 4.63 |
| unequal_sd | analytic | 10.40 (0.57) | 12.50 (0.58) | 2.10 (0.81) | |
| | hdbayes | 10.41 (0.60) | 12.52 (0.89) | 2.11 (1.07) | 6.85 |
| one_study | analytic | 10.83 (0.41) | 12.50 (0.58) | 1.67 (0.71) | |
| | hdbayes | 10.81 (0.42) | 12.51 (0.55) | 1.70 (0.69) | 4.34 |
| rbest_crohn | analytic | -46.7 (4.5) | -29.2 (14.0) | 17.5 (14.7) | |
| | hdbayes | -45.8 (4.5) | -29.3 (14.0) | 16.5 (14.8) | 87.5 |
| synthetic_pscl_continuous_imbalanced_v1 | analytic | 22.09 (0.51) | 24.95 (0.77) | 2.86 (0.92) | |
| | hdbayes, covariates | 21.77 (0.49) | 25.04 (0.61) | 3.28 (0.80) | 6.10 |
| | hdbayes, adjust false | 22.11 (0.52) | 24.96 (0.73) | 2.84 (0.89) | 7.37 |

NPP, continuous (quadrature: one common a0; hdbayes: one a0 per study, posterior means):

| Dataset | Engine | a0 | Control mean | Treatment mean | Mean difference | Outcome sd |
|---|---|---|---|---|---|---|
| two_studies | quadrature | 0.544 | 10.36 (0.42) | 12.50 (0.58) | 2.14 (0.72) | |
| | hdbayes | 0.565 / 0.531 | 10.41 (0.43) | 12.51 (0.57) | 2.10 (0.71) | 4.39 |
| conflict | quadrature | 0.013 | 10.78 (0.80) | 12.50 (0.58) | 1.72 (0.99) | |
| | hdbayes | 0.028 / 0.070 | 11.37 (0.95) | 12.50 (0.57) | 1.13 (1.11) | 4.46 |
| unequal_sd | quadrature | 0.568 | 10.40 (0.57) | 12.50 (0.58) | 2.10 (0.81) | |
| | hdbayes | 0.020 | 10.40 (0.78) | 12.50 (0.58) | 2.10 (0.98) | 4.55 |
| one_study | quadrature | 0.534 | 10.80 (0.45) | 12.50 (0.58) | 1.70 (0.74) | |
| | hdbayes | 0.582 | 10.83 (0.43) | 12.50 (0.56) | 1.68 (0.71) | 4.26 |
| rbest_crohn | quadrature | 0.498 | -47.9 (6.4) | -29.2 (14.0) | 18.7 (15.4) | |
| | hdbayes | 0.45 to 0.51 | -47.2 (6.2) | -29.3 (14.1) | 17.9 (15.3) | 86.5 |
| synthetic_pscl_continuous_imbalanced_v1 | quadrature | 0.543 | 22.07 (0.54) | 24.95 (0.77) | 2.88 (0.94) | |
| | hdbayes, covariates | 0.687 | 21.79 (0.45) | 25.04 (0.60) | 3.25 (0.75) | 6.00 |
| | hdbayes, adjust false | 0.585 | 22.10 (0.54) | 24.95 (0.74) | 2.85 (0.92) | 7.30 |

NO_BORROW and FULL_POOL (control and effect; the four synthetic continuous cases share one current trial, so NO_BORROW
has one row for them):

| Dataset | Engine | NO_BORROW control | NO_BORROW effect | FULL_POOL control | FULL_POOL effect |
|---|---|---|---|---|---|
| synthetic_concordant_v1 | analytic | 0.344 (0.083) | 0.043 (0.103) | 0.304 (0.025) | 0.083 (0.066) |
| | hdbayes | 0.340 (0.083) | 0.043 (0.105) | 0.304 (0.025) | 0.080 (0.067) |
| synthetic_conflict_v1 | analytic | 0.281 (0.078) | 0.025 (0.098) | 0.458 (0.027) | -0.151 (0.064) |
| | hdbayes | 0.278 (0.080) | 0.023 (0.098) | 0.458 (0.027) | -0.159 (0.066) |
| rbest_as_placebo | analytic | 0.250 (0.144) | 0.327 (0.174) | 0.248 (0.019) | 0.329 (0.097) |
| | hdbayes | 0.236 (0.141) | 0.346 (0.169) | 0.247 (0.019) | 0.336 (0.101) |
| synthetic_pscl_imbalanced_v1 | analytic | 0.442 (0.068) | 0.106 (0.084) | 0.440 (0.026) | 0.108 (0.056) |
| | hdbayes, covariates | 0.424 (0.060) | 0.136 (0.075) | 0.399 (0.028) | 0.160 (0.053) |
| | hdbayes, adjust false | 0.439 (0.068) | 0.111 (0.084) | 0.440 (0.026) | 0.110 (0.055) |
| synthetic continuous (current trial) | analytic | 10.40 (0.77) | 2.10 (0.96) | | |
| | hdbayes | 10.40 (0.82) | 2.09 (0.99) | | |
| two_studies | analytic | | | 10.35 (0.30) | 2.15 (0.65) |
| | hdbayes | | | 10.44 (0.31) | 2.06 (0.66) |
| conflict | analytic | | | 14.88 (0.28) | -2.38 (0.64) |
| | hdbayes | | | 14.82 (0.31) | -2.32 (0.64) |
| unequal_sd | analytic | | | 10.40 (0.47) | 2.10 (0.75) |
| | hdbayes | | | 10.40 (0.49) | 2.09 (1.07) |
| rbest_crohn | analytic | -63.1 (13.9) | 33.9 (19.7) | -45.8 (3.3) | 16.6 (14.4) |
| | hdbayes | -62.7 (18.9) | 33.3 (23.1) | -45.3 (3.4) | 16.1 (14.6) |
| synthetic_pscl_continuous_imbalanced_v1 | analytic | 21.80 (0.93) | 3.15 (1.21) | 22.14 (0.39) | 2.81 (0.86) |
| | hdbayes, covariates | 21.61 (0.87) | 3.45 (1.07) | 21.81 (0.39) | 3.24 (0.73) |
| | hdbayes, adjust false | 21.82 (1.06) | 3.12 (1.30) | 22.14 (0.40) | 2.80 (0.84) |

Why they differ. Without covariates and with similar sds the engines agree to within a tenth of a posterior sd (binary)
or 0.1 outcome units (continuous; 0.9 on the Crohn data, where the control's posterior sd is 4.5); what is left comes from the priors (binary: N(0, 1.8^2) on the logit instead of Beta(1, 1); treatment N(0, 10^2) on the log odds ratio instead of a Beta on its rate)
and from estimating one variance instead of treating each arm's sd as known. That shared variance is the main
difference on the continuous endpoint: when the historical sd is twice the current one (`unequal_sd`) PP_FIXED's pooled
sd rises to 6.85, which widens the treatment arm (sd 0.89 instead of 0.58) although no external patient is treated, and
NPP's a0 falls to 0.02 because the sample variances disagree, while the known-sd quadrature keeps 0.57. Under conflict
the per-study a0 of hdbayes borrows slightly more than the common a0 (0.03 / 0.07 against 0.013), so the control moves
from 10.78 to 11.37. Binary NPP shows the same on `synthetic_conflict_v1`: one a0 per study stays near 0.5 to 0.57,
while the common a0 falls to 0.41, because each study alone carries less evidence of the conflict than the three
together; the control rate stays at PP_FIXED a0 = 0.5's value (0.442) instead of 0.414. Where one study conflicts with
the others, its own a0 falls (`rbest_as_placebo`: 0.29 for one study, 0.46 to 0.58 for the rest; the engine tests check
this with a conflicting and an agreeing study). The anchors follow the same pattern: without covariates the two engines agree closely, except where one variance is
estimated from few patients with very different arm sds (Crohn's NO_BORROW: control sd 18.9 instead of 13.9, the pooled
outcome sd 82 against the control's own) or the historical sd differs (`unequal_sd`'s FULL_POOL treatment arm). With covariates the effect moves (binary RD 0.108 to 0.162, continuous 2.86 to 3.28) because the
external controls are imbalanced on them; `adjust` false brings hdbayes back to the earlier engines.

## Tests

`test-power-prior-hdbayes.R` (fits small, about 15 s): patient rows by study and the no-study-column fallback; lm.npp
data (normal equations with the aliased treatment column, arrays for one study); default engines and the refusal of 1.x
analyses; binary and continuous agreement with the closed form in large samples for a common and per-study a0, within
0.1 posterior sd plus 4 MCSE; a study with a0 = 0 equals leaving it out, also with covariates shifted in that study
(the standardisation leaves it out); with covariates a0 = 0 and NO_BORROW against `glm.post`, and
the reported effects against the g-computation of the draws (1e-12); continuous scale invariance (outcome x 10, every
summary x 10 to 1e-6) for PP_FIXED and NPP; NPP a0 under conflict and unequal sds, and Beta(2000, 1) / Beta(1, 2000)
approaching PP_FIXED a0 = 1 / 0. Binary NPP: log C_h(a0) against the one-dimensional integral (within 0.02), the a0
posterior and p_control against numerical integration for one study (two current-trial rates), identical studies get the
same a0 and a conflicting study a smaller one, covariates, Beta(2000, 1) / Beta(1, 2000) approaching PP_FIXED a0 = 1 / 0.
Binary intercept prior: with 0 of 30 control events p_control matches the one-dimensional integral under N(0, 1.8^2).
Anchors: NO_BORROW against `glm.post` and with no historical study, NO_BORROW and FULL_POOL against PP_FIXED at a0 = 0 /
1 (binary with covariates, continuous; survival in `test-survival-power-prior-hdbayes.R`), FULL_POOL refusing an a0 and
an empty history, the refusal of saved 1.x anchor analyses, engine analytic as before. Existing tests of the
closed-form and quadrature engines pin those engines (`closed_form_anchor` in the R test helpers).

Python: `test_continuous_methods.py::test_power_priors_default_engine_hdbayes_end_to_end` runs both engines through the
plan and the runner (covariates fitted from the records, summary data as pseudo-patients, schema, prior ESS, no ELIR ESS in
the comparison block); the Studio tests check that the covariate answer reaches PP_FIXED and NPP only on the endpoints
where they fit covariates (the anchors as well), and `test_studio_session.py` runs the Studio's server callbacks in a real Shiny session over
the websocket (open an example, render the method list and the setup bar, choose PP_FIXED and NPP, press Run, get the
approval dialog) on a binary, a continuous and a survival example. `test_schemas_register.py` checks the pinning:
drafted plans carry the engine and method version, a plan approved under PP_FIXED 1.2 and the saved pre-pinning example
plan are refused, naming the engine settles it. The smoke workflow's template (`workflow.example_template`) names
the analytic engine of PP_FIXED and the anchors, since it runs without CmdStan. Tests that check the closed forms pin the reference engines; tests about something else that
run the example plans use the reference engines only where CmdStan is missing (`tests/conftest.py`,
`reference_power_prior_engines`). The hdbayes tests skip where hdbayes, cmdstanr or CmdStan is missing: GitHub CI has no
CmdStan, so it does not fit hdbayes; the mini's full suite does.

## Not done

- No covariate-by-treatment interaction; the slopes are shared by current and external patients.
