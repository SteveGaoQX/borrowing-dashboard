# B10 — srEC selective borrowing

**Method.** Frequentist, patient-level *selective* borrowing of external controls (ECs) for a randomized trial.
srEC (Gao et al. 2025) starts from the trial-only doubly robust (AIPW) estimator, estimates for every EC a bias term
(how far its outcome is from what the trial's outcome model predicts), and uses an adaptive lasso to set the bias of
comparable ECs exactly to zero; only those ECs enter the efficient augmented calibration-weighting (ACW) estimator.
The survival version estimates survival curves / RMST differences without assuming proportional hazards. srEC has no
binary version (neither paper nor package), so this row has no binary endpoint.

Papers: Gao C, Yang S, Shan M, Ye W, Lipkovich I, Faries D (2025) *Biometrika* 112(2):asae069 (arXiv 2306.16642,
continuous); same authors, ICML 2025 (arXiv 2410.18409, survival). Review row B10.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot path |
|---|---|---|---|---|---|---|
| 1 | Gaochenyin/SelectiveIntegrative (`srEC`, `srEC_Surv`) | github package | 2.0, HEAD c126485d (2025-05-14) | https://github.com/Gaochenyin/SelectiveIntegrative | continuous (ATE), survival (RMST / survival curves, no PH) | `codebase/packages/SelectiveIntegrative_Gaochenyin/` (snapshot of c126485; the StatsBench copy in `code/` was removed 2026-12-02, same R code) |

Not kept (Steve, 2026-12-20): IntegrativeStats/SelectiveIntegrative 0.5 (a refactor of the same authors' continuous code,
https://github.com/IntegrativeStats/SelectiveIntegrative) and IntegrativeStats/intFRT (conformal selective borrowing, a
different method; https://github.com/IntegrativeStats/intFRT). Their snapshots are not in the repository.

**Where SelectiveIntegrative 2.0 came from** (the brief asked): `packageDescription("SelectiveIntegrative")` gives
`RemoteType github`, `RemoteUsername Gaochenyin`, `RemoteRepo SelectiveIntegrative`, `RemoteSha c126485dda959982198b3deb93487e1a0a24350f`,
`Packaged 2025-07-21 18:08:56 UTC; stevegao`. It is installed in the **system** R library
(`/Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/library`), not in `codebase/.library` as LIBRARY_LOG.md
states. c126485 is the current HEAD of Gaochenyin/SelectiveIntegrative. The higher version number (2.0) belongs to the
original authors' repository.

## Which one we use and why

Gaochenyin/SelectiveIntegrative 2.0: the repository the survival paper cites, the only one with survival code
(`srEC_Surv`), and what MDS-1 M8 uses. Continuous SE: `eq4_se/srec_eq4.R` (the paper's Eq. 4, default) or
`bootstrap_bc/srec_bc_boot.R` (bootstrap, option); survival SE: `boot/srec_surv_boot.R` (bootstrap, as the paper).

In the Studio this is method SREC (`engines/R/34_engine_srec.R`, register entry SREC in
`src/dynborrow/register/methods.yaml`): the engine sources the three wrappers above and calls the installed package;
all listed covariates enter every model, outcome learner glm, survival grid `n_grid` equal steps up to t*.

What the Studio adds around the package (the package itself is called as written):

- Survival follow-up beyond the dataset's last time break is censored there before the point fit and the bootstrap,
  as in the other survival engines; the result warns how many records were censored. These patients are known to be
  alive at t*. The package counts survival at t* as I(Y > t*), so when t* is the last break (the default when both
  current arms are followed beyond it) they are censored just after it (1e-6 of t* later); otherwise they would count
  as not surviving to t*. Nothing after t* enters the estimate (the augmentation stops at t*, the censoring survival
  is read at t*): the result equals that of the same data censored well after t* (test-srec.R).
- t* is at most the shorter of the two current arms' longest follow-up and the last time break (as PSKM's tau); the
  last grid point is t* itself; a first grid point t*/n_grid before the earliest follow-up time is refused (the
  package's cumulative-hazard lookup fails there). The times and the grid are both divided by t*; a time within 1e-9
  (in units of t*) of a grid point is put on it, so a time equal to a grid point in the data's unit stays equal to it
  (e.g. t* = 3.9, n_grid = 3, earliest time 1.3: 1.3 / 3.9 is above 1/3 in floating point). The same check, in the
  same units, runs in the run gate, in the planning tools' plan check (sensitivity values included) and in compare-all
  screening, which leaves srEC out with the reason (`survival.srec_survival_issues`); the engine checks again.
- Survival covariates are centred at their mean over trial and external records before the fit: with the snapshot's
  `reference = 'zero'` the Cox risk is computed at the covariates as given and overflows far from 0 (a year 2020 with a
  coefficient 0.4 is exp(808)). The result is the same (test-srec.R: x1 + 60 and x1 + 2000).
- "Borrowed directly" = the external controls whose bias term the adaptive lasso sets to zero; they enter the effect
  estimate. The other records still enter the nuisance fits. Continuous: every external record enters the
  calibration weights and the external outcome model (fitted on the external records only); the trial outcome model
  and the propensity score use the trial records. Survival: every record enters the trial-membership model and the
  Cox models for events and for censoring (one model each on trial and external records, with a source term); the
  propensity score uses the trial records. The selective estimate reuses these fits (srEC_Surv passes the full-data
  membership probabilities to `aipcw.S0.est()`, so its refit branch does not run) and adds one logistic model on the
  external records: which of them are borrowed, given the covariates (`fit.b`). The package also fits a Cox model with
  the borrowed records as trial (`fit.event.update`) whose result is not used.
- The package uses caret and nleqslv without listing them in its DESCRIPTION: `codebase/setup_library.R`, CI and the
  cluster setup jobs install them first.
- Fit warnings (glm separation, non-convergence) are shown: the point fit's one by one, the bootstrap's counted by kind.
- Two defects of `srEC_Surv` (Codex review of PR 54; Steve's choices of 2026-12-20, survival card items 2 and 3):
  - The Cox risk (`predict(type = 'risk')`, centred at the sample mean) and the baseline hazard
    (`basehaz(centered = FALSE)`, at zero) had different references, so the result depended on where the covariates
    are zero. Fixed in the snapshot (version 2.0.1, `reference = 'zero'`); the engine refuses survival with 2.0.
  - The augmentation term h (dN - Y dLambda) is multiplied by the gap between consecutive follow-up times, so the result
    depends on the time unit. Removing the factor was tried and is not used: in 200 simulated datasets (300 trial + 300
    unbiased external, censoring none / 30% Cox / 30% misspecified before t*) the trial-only S0(t*) stayed unbiased
    either way, but its SD rose from 0.048 / 0.072 / 0.071 to 0.062 / 0.093 / 0.087 and the selective S0(t*) bias went
    from -0.016 / -0.034 / -0.041 to -0.027 / -0.055 / -0.067 (Skipjack jobs 3002925, 3003239, 3003240). The package
    formula is kept, and the engine gives the package the time in units of t* (t* = 1) and converts the RMST back, so
    the result does not depend on the unit of the data.
  - Regression test: `engines/tests/testthat/test-srec.R`, the same data in days and months and with x1 + 60 give the
    same estimate, SE and number borrowed.
- In the same simulation the selective S0(t*) is biased low (-0.016 to -0.041) although the external controls are
  unbiased; this is the package's selection step, not changed.

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B10_srec/smoke_test.R      # ~13 s; writes smoke_result.json
```

Step 0 checks the installed 2.0 functions are identical to the snapshot in `codebase/packages/SelectiveIntegrative_Gaochenyin`; step 1 `srEC()` on continuous data (trial n = 300,
2:1; 300 ECs, 30 % with an unexplained +2 shift; truth ATE 1); step 2 `srEC_Surv()` on exponential survival data with
administrative censoring (RMST at τ = 4). Without SelectiveIntegrative 2.0, caret, glmnet, nleqslv or survival it
writes status not_run.

What the single smoke data set showed (one draw — not a property): continuous srEC kept 6/300 ECs, final 0.807
(sd 0.074) vs trial-only AIPW 0.801 (sd 0.126) and naive ACW-with-all-ECs 0.464 (biased); the share of biased ECs among
kept and rejected ECs was similar (33 % vs 33 %). Survival: 261/300 ECs kept, RMST(4) difference 0.236 vs trial-only
0.279 vs truth 0.253.

## Endpoint gaps

| endpoint | status |
|---|---|
| continuous | covered (`srEC`). SE: candidate 1's `estimate_hc` puts 1 where the paper's Eq. (4) has pr(b = 0 \| X), so its SE is too small (runs/5, coverage 0.76–0.81); `eq4_se/srec_eq4.R` calls `srEC()` with that term put back as the share of ECs kept, the "denom" variant of runs/5 (coverage 0.918, 0.948, 0.926); test `eq4_se/test_srec_eq4.R`. The package snapshot is not changed. Option: bootstrap SE, `bootstrap_bc/srec_bc_boot.R` (test `bootstrap_bc/test_srec_bc_boot.R`). In the Studio: SREC. |
| survival | code exists in candidate 1 (`srEC_Surv`; RMST / survival curve, no PH). **No standard error is returned** — the paper uses a bootstrap (B = 50); `boot/srec_surv_boot.R` does it (test: `boot/test_boot.R`, equal to runs/4 to 9.2e-16 under the original 2.0; under the Studio's 2.0.1 it checks `boot/expected_2.0.1.csv`, up to 0.006 from 2.0's values; runs/4 not rerun under 2.0.1). In the Studio: SREC. Known quirk: the lasso response gets a +h/2 offset from `RMST.surv` prepending S(0) = 1 (run_M8_srEC.R header). Nuisance models are hard-coded `glm` / `coxph` (paper uses SuperLearner). |
| binary | none: srEC has no binary version (neither paper nor package) |
| count | none |

## TODOs

- Done 2026-12-02: snapshot (codebase/packages/SelectiveIntegrative_Gaochenyin), bootstrap wrapper (`boot/`), selection
  quality in repeated simulation (runs/5: about 5 of 300 ECs kept; ACW.final unbiased, SE too small).
- Done 2026-12-20: continuous SE from Eq. (4) (`eq4_se/`) by default, the bootstrap (`bootstrap_bc/`) as an option
  (Steve 2026-12-20); srEC in the Studio as SREC (continuous and survival).
- Note the doc/code swap in `srEC_Surv` (roxygen says `X.pred.c` = event model; the code uses `X.pred.f` for events).
