# PSKM: propensity-score-stratified Kaplan-Meier borrowing (survival)

Register entry `PSKM` 1.0 (review row B3). Method: Chen et al. (2024), Pharm Stat 23:645–661 (RCT augmented with
external controls); single-arm version Chen et al. (2022), J Biopharm Stat 32:400–413. Code: `engines/R/33_engine_pskm.R`.

## What the engine computes

1. Propensity score of current-trial membership: logistic regression on the listed covariates (main effects), psrwe
   `psrwe_est(ps_method = "logistic")`.
2. `n_strata` strata at quantiles of the PS of **all current participants, both arms** (`stra_ctl_only = FALSE`), as in
   the paper (section 2.2); external controls outside the current PS range are trimmed (`trim_ab = "both"`).
3. Borrowing: `psrwe_borrow(total_borrow = A, method = "distance")`. A is split over strata in proportion to the PS
   overlapping coefficient r_k, capped at each stratum's external count; external weight λ_k = A_k / n_ext,k.
4. In stratum k: control Kaplan-Meier from the current controls (weight 1) and the retained external controls (weight
   λ_k); treated Kaplan-Meier from the current treated. At τ: S_T(τ), S_C(τ), RMST of each arm up to τ, and the log-rank
   O − E of the treated arm up to τ.
5. Strata combined with weights n_k / n of current participants (paper eq. 4), for the differences and for the arm values,
   so each difference equals treatment minus control.
6. SE: the paper's simple jackknife (Appendix A; psrwe `stderr_method = "sjk"`): delete one retained patient at a time,
   strata and A_k fixed. Computed in vectorised base R (from `codebase/methods/B3_pskm/runs/3/fastjk.R`, Sijia's PR #30),
   about 100 times faster than psrwe; equal to psrwe to 1e-9 in `engines/tests/testthat/test-pskm.R` on every suite run.
7. Wald intervals (`jackknife_confidence`) and Wald z-tests for the three statistics (`survival.tests`) and for the
   plan's decision rules on the quantities PSKM estimates (`frequentist_decisions`).

## Limits the engine enforces

- Every stratum needs at least 2 current treated and 2 current controls (a curve, and a jackknife that never deletes its
  last patient); otherwise the run stops and asks for fewer strata.
- psrwe measures the overlap only in strata with at least 10 retained external controls. With A > 0 and no such stratum,
  or a measured overlap of 0 in every stratum, the run stops with the reason (A has nowhere to go); with A = 0 it runs
  without borrowing.
- Every external study needs its number of patients n (for the record count check and the starting A).
- A covariate may not be one of the record columns (time, event, arm, source, study, id): the PS must not be fitted on
  the outcome or the design.
- With 0 or 1 external control left after trimming to the current trial's PS range, no overlap can be measured: A > 0
  stops with the reason, A = 0 runs without borrowing.
- When the jackknife SE of a statistic is 0 (for example τ before the first event) the estimate is reported and no test is
  computed (`note` on the test, a warning for a decision rule).
- Every method of a plan is compared at PSKM's τ: drafting (compare-all, the planning tools) sets the plan's t* to τ
  when the plan sets no t*, and the gates (plan check and runner, so every entry: Studio, agent, CLI) refuse a plan whose
  t* (set or default) differs from a PSKM τ, a grid value on τ included. Studio's confirmation shows that t*, and the
  run checks and the exported appendix compare the control arms at it. The engine also warns on a mismatch. In a comparison τ must also be at most the last time break, the furthest point the piecewise
  survival methods estimate; otherwise compare-all leaves PSKM out and says why. Studio's τ field shows and checks this
  limit, and compare-all runs no grid on τ (one comparison, one time point).

## Decisions and where each is implemented and checked

| Decision | Source | Code | Test |
|---|---|---|---|
| Strata on all current participants (both arms), not current controls only | the paper, section 2.2; Steve 2026-12-20 ("不应该按 current control 切") | `psrwe_est(..., stra_ctl_only = FALSE)` in `engine_pskm_psrwe` | `test-pskm.R` "strata are cut on all current participants" |
| Three statistics all computed; RMST difference reported first when methods are compared | Steve 2026-12-19/20 ("这三个可以都算一下……优先 report 这个 RMST difference") | `estimates` (RMST and survival of each arm and their differences), `survival.tests` (RMST difference first, survival difference, log-rank); the plan's rule on `rmst_difference` drives the verdict | `test-pskm.R` psrwe agreement; `tests/test_pskm.py::test_round_trip_and_verdict` |
| SE: jackknife | the paper (section 5 recommends it); Steve 2026-12-19 ("默认 jackknife 吧") | `pskm_estimates` | `test-pskm.R` "equal psrwe ... sjk" (3 settings of A, τ, K) |
| A prefilled min(0.8 n_C, n_E), same rule as PSCL | Steve 2026-12-19 ("零点八乘 NC……如果 external 没有那么多……PSCL 也是得那样子") | `plans.pscl_default_total_borrow`; `screening.example_values` (compare-all; the agent reads it from `list_methods` `example_values` and the draft's PSKM question, never computes it) | `test_pskm.py::test_starting_A_...`, `::test_compare_all_...`; `test_pscl.py` (PR #49) |
| τ required, no default, set by the analyst from the estimand | Steve 2026-12-19 ("必须让 analyst 按 estimand 自己填，这个必须的") | register `required: [total_borrow, tau]`; engine stops without it; Studio field starts empty and the run waits (`REQUIRED_VALUES`); the agent is told not to choose it (prompt v0.17) | `test-pskm.R` "tau is required"; `test_pskm.py::test_register_...`, `::test_studio_lists_...`, `::test_gate_...` |
| τ within the current trial's follow-up | KM undefined beyond follow-up | engine and gate (`survival_param_issues`) | `test-pskm.R`, `test_pskm.py::test_gate_...` |
| Per-stratum follow-up warning counts every control with weight > 0 (current controls, and the external controls where something is borrowed); a stretch carried by external controls alone is named | the control curve is the weighted pool | engine warnings | `test-pskm.R` "follow-up: ..." |
| Tied deaths that use up a risk set give survival exactly 0 (and a jackknife SE of exactly 0, so no test) | 1 − d / Y can miss 0 by rounding | `pskm_stratum` (weight still alive summed on its own) | `test-pskm.R` "a risk set used up ..." |
| Test sides: analyst's choice of two options, one-sided 0.025 (default) or two-sided 0.05 | Steve 2026-12-19 ("应该让他选"; "肯定就只有两个选项嘛") | param `test_sides`; Studio verdict judges a two-sided p at twice the one-sided level and only in the rule's direction (`studio_support.verdicts`) | `test-pskm.R` "tests"; `test_pskm.py::test_round_trip_and_verdict` (both options) |
| K = 5 strata by default | the paper; Steve 2026-12-19 ("K 切五层，没错") | register default `n_strata: 5` | `test_pskm.py::test_register_...` |
| No hazard model, no hazard ratio; covariates only in the PS | the paper | `survival.log_hr.computed = false`; a `log_hr` rule gets no test and a warning | `test-pskm.R` "tests" |
| Wrap the authors' package | Steve 2026-12-18 (wrap authors' packages) | strata and borrowing from psrwe; statistics equal psrwe's | `test-pskm.R` |
| Steve's T-RECS `PSKM.R` (strata on current controls, bootstrap SE, RMST only) is not used | Steve 2026-12-20 | not called by the engine; kept in `codebase/methods/B3_pskm/code/` as the T-RECS copy | — |

## Not done (recorded, not hidden)

- The overlap r_k is computed by psrwe from current controls and external controls only; the paper uses all RCT
  patients. psrwe has no switch for it; we follow psrwe (as PSCL does).
- Studio holds one analyst value per method, so its field for PSKM is τ; in Studio A runs at the prefilled value (shown
  in the plan and in the review question). A is changed through the plan (agent or CLI, `overrides`) and is in the
  compare-all grid (`DEFAULT_GRIDS`: 0.5 and 1.5 times A, as for PSCL).
- Studio draws no PSKM Kaplan-Meier curves (the survival curve figure shows the Bayesian methods' posterior curves only).
- No operating-characteristics simulation of PSKM in this platform yet; Sijia's PR #30 reproduces the paper's Tables 4–7
  with psrwe (128 of 129 checks), which covers the method, not this engine's wiring.
- External studies given only as interval summaries cannot be used (each patient's covariates are needed).
