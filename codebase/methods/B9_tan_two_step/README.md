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

## TODOs

- Locate the "Rockfish run, validated 2026-09-15" that reproduces the paper's anchors (power 0.885, max type I error
  0.097 with Web Appendix C parameters λ0 = 0.043, p_lost = 0.05, w_down = 0.6, d_target = 655, accrual 34/month,
  c = 8.25). Not found on this Mac; copy script and output into `runs/` when found, or run task T3-8 of
  `platform_todo_detail.md`.
- Wrap `TAN_method()` as an engine (`engines/`) with a register entry (B9 has no `method_id` in `methods.yaml`). Keep
  coxph's robust SE as in `TAN_method.R`, and check for zero events in either control group before calling it.
