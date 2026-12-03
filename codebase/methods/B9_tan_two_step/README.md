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
| 1 | `tan_exp_twostep()` in `run_M6_TAN.R` (MDS-1 reference) | in-house | file of 2026-07-24 | `stat_ai/master_dataset/reference/run_M6_TAN.R` | survival (exponential, both steps) | `codebase/methods/B9_tan_two_step/code/run_M6_TAN.R` |
| 2 | `TAN_method()` in `TAN_method.R` (RWD_survival project) | in-house | file of 2026-04-02 | `stat_ai/tmp/reference/multi_type_data/R/func/TAN_method.R` (= `Codex/RWD_survival/TAN_method.R`; Rockfish copy under `~/research_project/RWD_survival`) | survival (Cox, both steps) | `codebase/methods/B9_tan_two_step/code/TAN_method.R` |
| 3 | `run_exponential_twostep_simulation.R` (StatsBench RDB_006 agent) | in-house (agent-written) | 2026-07-03 | `stat_ai/workspace 2/RDB_006_…/workspace/outputs/codes/` | survival (exponential) | not saved — known defects (wrong λ0, eps = 0.5 continuity correction, fitted c); not a reference |

Paper URLs checked 2026-10-19 with `curl -sI`: doi.org → 302 to the publisher; PMC9519429 → 200; arXiv 2108.07335 → 200.

## Which one we use and why

Candidate 1. The paper says it used an exponential model in both steps for its Section 3 simulations (§2.2.2, "While
we used an exponential model in steps 1 and 2 in the simulations of Section 3 …"); candidate 1 is exactly that, in
closed form, and it is the MDS-1 reference whose output an independently written implementation matched bit for bit
on 22 columns (`stat_ai/master_dataset/README.md`, "End-to-end test with a genuinely independent implementation").
Candidate 2 (Cox in both steps) is the paper-named alternative and is run alongside in the smoke test for comparison.
Note: `coxph(..., weights = w)` with non-integer weights returns a **robust** (sandwich) variance by default, so
candidate 2's SE and test differ from the model-based SE of candidate 1 (adapters/M6_TAN.md).

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B9_tan_two_step/smoke_test.R      # < 1 s; writes smoke_result.json
```

It simulates 150 treated + 75 concurrent controls + 150 external controls (three covariates, exponential times,
administrative censoring, external hazard ×1.10), runs candidate 1, refits the same exponential model with
`glm(poisson, offset = log(time), weights = w)` as an independent check (agreement 3e-12 on β, 8e-7 relative on SE),
checks that the estimate lies between the no-borrowing and full-pooling fits, and runs candidate 2. Result on this Mac
2026-10-19: **ok** (see `smoke_result.json`).

## Endpoint gaps

| endpoint | status |
|---|---|
| survival | covered (exponential closed form; Cox via candidate 2). Weibull/PWE versions of the same two steps are not written. |
| binary, continuous, count | no paper, no code. The two-step recipe is model-agnostic (any regression with a weight), but c would need recalibrating per endpoint. |
| covariates | the paper's models contain no covariates; covariate balancing is a prerequisite step (§2.3). A covariate-adjusted version is not defined in the paper. |

## Validation runs

`runs/` (details in `runs/README.md`): the exponential two-step equals the Poisson GLM and survreg fits of the same
model to 1e-12, with the right limits at c = 0 and c = 1e6; the Cox two-step equals a base-R weighted Cox model, and its
SE is coxph's robust one; the paper's Section 3 is reproduced with c = 8.25 (power 0.885, maximum type I error 0.098
against the paper's 0.097; 195 of 195 checks).

## TODOs

- Wrap candidate 1 as an engine (`engines/`) with a register entry (B9 has no `method_id` in `methods.yaml`).
- Decide whether the platform exposes the Cox variant; if so, pin `robust = FALSE` explicitly (runs/2: TAN_method's SE
  is the robust one).
