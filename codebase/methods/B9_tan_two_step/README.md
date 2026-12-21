# B9 — Frequentist two-step hybrid control arm (Tan et al. 2022)

**Method.** Step 1 fits a survival model to the controls only (concurrent vs external) and turns the estimated
external-vs-concurrent log hazard ratio β̂_ext into one common weight `w = exp(−c·|β̂_ext|)` for every external
patient. Step 2 fits the same survival model to all patients (treated, concurrent controls, external controls with
weight w) and tests the treatment log-HR with a one-sided Wald test. It is frequentist: the output is a point estimate,
a model-based SE / CI and a reject decision; c is fixed in advance by simulation (the paper uses c = 8.25).

Paper: Tan WK, Segal BD, Curtis MD, et al. (2022) *Contemp Clin Trials Commun* 30:101000,
doi:10.1016/j.conctc.2022.101000 (PMC9519429, arXiv 2108.07335). Review row B9 in
`stat_ai/borrowing_review/borrowing_methods_table.md`.

## Candidate code

The authors released **no code** (verified: the journal/PMC supplement is `mmc1.docx`, prose only). All candidates are in-house.

| # | name | kind | version | URL / location | endpoints | snapshot path |
|---|---|---|---|---|---|---|
| 1 | `tan_exp_twostep()` in `run_M6_TAN.R` (MDS-1 reference) | in-house | file of 2026-07-24 | `stat_ai/master_dataset/reference/run_M6_TAN.R` | survival (exponential, both steps) | **removed 2026-12-18** (Steve: Cox only) |
| 2 | `TAN_method()` in `TAN_method.R` (RWD_survival project) | in-house | file of 2026-04-02 | `stat_ai/tmp/reference/multi_type_data/R/func/TAN_method.R` (= `Codex/RWD_survival/TAN_method.R`; Rockfish copy under `~/research_project/RWD_survival`) | survival (Cox, both steps) | `codebase/methods/B9_tan_two_step/code/TAN_method.R` |
| 3 | `run_exponential_twostep_simulation.R` (StatsBench RDB_006 agent) | in-house (agent-written) | 2026-07-03 | `stat_ai/workspace 2/RDB_006_…/workspace/outputs/codes/` | survival (exponential) | not saved — known defects (wrong λ0, eps = 0.5 continuity correction, fitted c); not a reference |

Paper URLs checked 2026-10-19 with `curl -sI`: doi.org → 302 to the publisher; PMC9519429 → 200; arXiv 2108.07335 → 200.

## Which one we use and why

Candidate 2, `TAN_method()` (Cox in both steps). Steve decided on 2026-12-18 to keep only the Cox version and remove
the exponential one ("那肯定用 cox 啊，不用 exponential … 你把 exponential 的给扔了吧"). The exponential model assumes
the control hazard is constant over time; when it is not and follow-up differs between groups, step 1's log-HR is
biased and so is the weight. Cox needs no such assumption. `TAN_method()` is also the code Steve's RWD_survival and
multi_type_data projects use.

Notes: `coxph(..., weights = w)` with non-integer weights returns a **robust** (sandwich) variance by default; the
code keeps that default (the paper does not say which SE to use). The paper's own simulations use the exponential
model, so there are no paper numbers for the Cox version to check against.

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B9_tan_two_step/smoke_test.R      # < 1 s; writes smoke_result.json
```

It simulates 150 treated + 75 concurrent controls + 150 external controls (three covariates, exponential times,
administrative censoring, external hazard ×1.10). It first checks that both control groups have events (and that a
zero-event example is reported as "undefined_step1"), runs `TAN_method()`, writes the two `coxph` fits out by hand and
checks w, β and the robust SE against them, and checks that the estimate lies between the no-borrowing and
full-pooling fits. Result on the mini 2026-12-18: **ok** (see `smoke_result.json`).

## Endpoint gaps

| endpoint | status |
|---|---|
| survival | covered (Cox in both steps, `TAN_method()`). Weibull/PWE versions of the same two steps are not written. |
| binary, continuous, count | no paper, no code. The two-step recipe is model-agnostic (any regression with a weight), but c would need recalibrating per endpoint. |
| covariates | the paper's models contain no covariates; covariate balancing is a prerequisite step (§2.3). A covariate-adjusted version is not defined in the paper. |

## Studio

`TAN_TWO_STEP` (`engines/R/37_engine_tan.R`, register entry in `src/dynborrow/register/methods.yaml`) calls
`TAN_method()` from `code/TAN_method.R` as written, on the participant-level records (every external study pooled into
one external group):
- reports the log HR of treatment vs control with coxph's robust SE and a Wald interval;
- `c` defaults to 8.25, the paper's design value (Web Appendix C);
- also reports the RMST difference at t* that `TAN_method()` returns. Neither the paper (no RMST) nor `TAN_method()`
  gives its SE; the engine's SE is a bootstrap (`n_boot`, default 100; `engines/R/39_rmst_bootstrap.R`): the treated,
  the trial controls and the external controls are resampled separately and both steps are redone, so the SE includes
  the estimated weight. Decision rules on `log_hr` and `rmst_difference` are one-sided Wald z-tests;
- refuses an external study given as interval summaries and a t* beyond the current trial's follow-up; the run gate
  checks these first. A log HR that is probably not estimable comes with a first warning (coxph stops near -20 with a
  finite SE; such bootstrap resamples are left out): a group without events (trial controls or external controls, step
  1 undefined; the treated), a coefficient coxph calls possibly infinite or not converged in either step (step 1 and
  the control groups count only when c > 0: with c = 0 the weight is 1 whatever step 1 gives), separation in
  the trial that the nearly-zero-weight external rows keep finite (the trial-only Cox fit diverges while the external
  weight is below 1e-3; with a real weight the external event times can make the pooled fit estimable), or a
  model-based SE more than 5 times the robust SE. Such a log HR is marked `estimable: false` and no decision rule is
  judged on it (the Studio shows no conclusion). A c so large that exp(-c |b|) is 0 to machine precision is refused,
  because coxph cannot fit zero weights;
- the SE is coxph's robust SE when the weight is not a whole number, its usual model-based SE when w = 1 (c = 0);
- `TAN_method.R`'s `library(dplyr)` and `library(survival)` would attach both packages in the engine process; the file
  is sourced into an environment where they do nothing and the functions it uses are supplied.

`engines/tests/testthat/test-tan.R` checks that the engine gives exactly what `TAN_method()` gives on the same records, and that the RMST SE is the SD of `TAN_method()` refitted on resamples drawn the same way
(c = 0, 8.25, 30); `tests/test_tan.py` checks the register, compare-all, the Studio tables and one run through the
runner with the result schema.
