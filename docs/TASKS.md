# Task list — AI Agent Dashboard for Dynamic Borrowing (project 07)

Updated 2026-10-18 morning. Status: **done** / **in progress** / **not started**. Suggested owners: A = engines & simulation, B = agent & evaluation, C = dashboard, exports & workflow study (to be agreed by the team on 10/20).
Overall: the kickoff thin slice is complete; by effort the project is roughly one third done.

## 0. Kickoff (due 2026-10-20 15:00 ET)
| # | Task | Status | Notes |
|---|---|---|---|
| 0.1 | Repository, environments (renv 108 pkgs, uv), README, ADR | done | `SteveGaoQX/borrowing-dashboard` (private) |
| 0.2 | Kickoff slides | deck done (v11); upload pending | artifact JnyBcXMCqD1WjDuNjNaP8z: export PPTX/PDF from Share and upload to Canvas 'Final project presentation 1' before 2026-10-20 15:00 ET |
| 0.3 | Add teammates as GitHub collaborators | done | 10/18: invitations (write) sent to ChesleaZ (Sijia Zhu) and thepianistalex (Lang Lang); pending acceptance |
| 0.4 | Agree division of labour + timeline with the team | not started | proposal in slide 11 |

## 1. Method register (deliverable: versioned method register)
| # | Task | Status | Notes |
|---|---|---|---|
| 1.1 | Register YAML: 20 entries, stable IDs, status labels, params schemas, data requirements, weight/ESS definitions | done | 6 `ready`: NO_BORROW, FULL_POOL, PP_FIXED, NPP, RMAP, SAM |
| 1.2 | Validation evidence written per ready method | done | corrected 10/17 after the agent flagged a stale "pending" line |
| 1.3 | Promote further methods with evidence: TEST_THEN_POOL ✅ (10/18), DISCOUNT_PRIOR ✅ (10/18: analytic engine + bayesDP cross-check, 65 assertions), EB_PP (StudyPrior, GitHub-only), EB_RMAP (EBrmap, GitHub-only), PS_PP / PS_SAM | in progress | each needs adapter + tests + evidence lines; see docs/ADDING_A_METHOD.md |
| 1.4 | CmdStan-dependent methods: COMMENSURATE ready 10/18 (own Stan program via rstan; psborrow2/CmdStan cross-check passed on Rockfish, job 32154842, 27/27); PS_COMMENSURATE, LEAP still open | COMMENSURATE done | run them on Rockfish through a remote runner: docs/ADR-002-remote-execution-rockfish.md (open questions listed there); still confirm scope with Prof. Xu |
| 1.5 | "How to add a method" guide (adapter template, register entry, tests, status rules) | done | docs/ADDING_A_METHOD.md (10/18) |

## 2. Statistical engines & numerical validation (deliverable: validated adapters, validation suite)
| # | Task | Status | Notes |
|---|---|---|---|
| 2.1 | Common input/output JSON contracts (dataset / plan / result schemas) | done | `src/dynborrow/schemas/` |
| 2.2 | Reference engines: closed-form fixed power prior; quadrature NPP (common a0) | done | oracle for the suite |
| 2.3 | Package adapters: BayesPPD (fixed, random a0), NPP::BerNPP_MCMC, RBesT rMAP, SAMprior SAM | done | version-pinned via renv |
| 2.4 | Cross-checks with prespecified tolerances; a0=0 / a0=1 degenerate checks; invalid-input handling | done | 74 testthat assertions |
| 2.5 | Reference runs: RBesT vignette (AS) reproduced; SAM weight = paper formula | done | `test-reference-runs.R` |
| 2.6 | Python (scipy) independent oracle vs R engines | done | 8 pytest incl. round trip |
| 2.7 | PSCL covariate route: synthetic participant-level data generator (covariates, imbalance, poor overlap) | done | `dynborrow.sim.participants`; truth by Gauss-Hermite quadrature (checked against Monte Carlo); 4 example datasets `examples/datasets/synthetic_pscl_*` (balanced, imbalanced, poor overlap, imbalance + outcome drift) |
| 2.8 | PSCL adapter: psrwe_est → psrwe_borrow → psrwe_compl (two-arm control augmentation), confidence interval labelled as frequentist | done | `engines/R/16_engine_pscl.R`; matches the independent `pscl_reference()` (17_reference_pscl.R) to 1e-12; result schema gained `frequentist_summary`; participant file snapshotted into each run dir; register PSCL → ready |
| 2.9 | PSCL diagnostics: PS overlap plot, standardized mean differences before/after, trimmed counts per stratum, per-stratum λ_s | done (data) | `borrowing.ps_diagnostics`: strata table (overlap, A_s, λ_s, stratum estimates), trimming, SMD before / after trimming / within strata, PS histogram counts, flags; plotting in the dashboard is 5.7 |
| 2.10 | PSCL degenerate checks: total_borrow = 0 equals current-only; allocation strategies recorded separately | done | test-pscl.R: A = 0 → post-stratified current-only (crude rate with equal strata), unchanged when external outcomes are flipped; single stratum → pooled composite likelihood; allocation in `ps_diagnostics.allocation` |
| 2.11 | Persistent R worker (avoid 2–5 s start-up per call) | dropped | not needed (decision 2026-10-17) |
| 2.12 | Continuous integration (GitHub Actions: pytest + testthat incl. Stan, renv cache) | done | green on every push since 10/18 (e.g. runs 39139331784, 39142573943); ~12 min |
| 2.13 | Continuous endpoint, stage 1: NO_BORROW, FULL_POOL, PP_FIXED, RMAP, SAM, PSCL on {n, mean, sd} arms (sd known) through schemas, register, gates, R engines, comparison block and the agent's planning tools | done (10/26) | `docs/design/CONTINUOUS_ENDPOINT.md`; `engines/R/22_engines_continuous.R`; RMAP = RBesT normal-endpoint article through the engine (equal to direct RBesT, 1e-10), SAM = SAMprior weight / prior, PSCL = `pscl_reference` 1e-12, power prior = closed form (`test-continuous.R`, `tests/test_continuous.py`); examples `rbest_crohn`, `synthetic_pscl_continuous_imbalanced_v1`. Stage 2 the same day: the dashboard pages show means, SDs and mean differences (both continuous examples in the picker), planning prompt planning-v0.4, `tests/test_app_continuous.py`, pages checked on a Rockfish compute node (`rockfish/run_app.slurm`). Stage 3 (10/27, `docs/design/CONTINUOUS_ENDPOINT.md`): TEST_THEN_POOL and DISCOUNT_PRIOR continuous (`engines/R/23_engines_continuous_stage3.R`; test-then-pool = z-test of the control means, equal to the closed form and to the WOW `TestAndPool_normal`; discount prior = closed-form p_hat and the fixed power prior with a0 = alpha, equal to bayesDP `bdpnormal` once its variances are pinned), planning prompt planning-v0.5. Not yet: OC simulator, MCP tools, NPP / COMMENSURATE continuous, survival (the LLM run on continuous requests: 4.6c) |

## 3. Statistical behaviour by simulation (deliverable: synthetic scenario generator, evaluation report)
| # | Task | Status | Notes |
|---|---|---|---|
| 3.1 | Scenario generator with known truth (agreement, directional conflict, sample sizes) | done (basic) | `sim/scenarios.py` |
| 3.2 | In-process R simulation runner (bias, RMSE, coverage, type I error / power, mean weight, MC SE, failed fits) | done | `engines/exec/simulate.R` |
| 3.3 | Demo: 6 scenarios × 6 methods, 500 reps (rMAP 100) + figure | done | `examples/oc_demo/`, `docs/figures/oc_demo.png` |
| 3.4 | Full suite: ≥1000 reps per scenario; grid over history shift, heterogeneity, current control size; all 9 non-PS configurations | done (10/18) | Rockfish array 32160924: 40 scenarios x 1000 reps x 9 configurations, 0 failed fits, median 9.4 min per scenario; `examples/oc_full/grid_v1/oc_summary.csv` + figures; headline table in docs/EVALUATION.md §2. Next: wider grid (p_c, number/size of historical studies, weaker/stronger priors) and PS-route scenarios |
| 3.5 | Add PSCL scenarios with covariate imbalance and poor overlap | done | 5 scenarios × effect {0, 0.7 logit} × total_borrow {0, 25, 50, 100} + NO_BORROW/FULL_POOL, 1000 reps: `scripts/run_oc_pscl.py`, `engines/exec/simulate_pscl.R`, `examples/oc_demo_pscl/FINDINGS.md`, `docs/figures/oc_pscl.png`. Key: unexplained drift toward worse external controls inflates type I to 0.25 at A = 100; Wald anti-conservative (≈0.04) at A = 0 |
| 3.6 | OC results in the dashboard, clearly separated from observed-data results | done (10/18) | Simulations page: metric vs historical shift per configuration (MC-SE bars), KPI tiles, selected-cell table, PSCL simulation table; reads examples/oc_full/grid_v1/oc_summary.csv; banner 'simulation — synthetic truth' |

## 4. Planning agent (deliverable: agent plan preview, annotated agent benchmark)
| # | Task | Status | Notes |
|---|---|---|---|
| 4.1 | Read-only tools (describe_dataset, list_methods, get_method_doc, validate_plan, submit_plan) | done | |
| 4.2 | System prompt with hard rules (no numbers, no invented specs, same-estimand only, anchors, no outcome-tuned parameters) | done | `agent/prompts/planning_system.md` |
| 4.3 | Orchestrator: draft → revise → confirm → execute → plan/execution correspondence | done | |
| 4.4 | Backends: Claude Agent SDK (dev, subscription login) and Gemini (end users) | done / Gemini untested | needs GEMINI_API_KEY to test |
| 4.5 | First live run (Claude): correct 4-config plan, 4 review questions, 47 s | done | 10/17 |
| 4.6 | Benchmark round 1: 18 annotated requests (valid / missing / unsupported / misleading) + scorer | done | 10/17: mean 0.94 with two annotation/scorer defects; after fixing them (any-configuration parameter match, report-only rules, flagged anchors) the saved plans re-score 18/18 = 1.00 (`benchmark/runs/20261017T202658-claude/summary_rescored.json`) |
| 4.6b | Benchmark v0.2 (19 requests: U01 now targets the elastic prior, V07 = commensurate vs anchors) and round 2 | done | 10/18: 19/19 = 1.00 across all four families, median 45 s, 8 turns; V07 plan used the register defaults and raised the tau-prior sensitivity as a blocking question; U01 refused the elastic prior with the catalogue reason |
| 4.6c | Benchmark round 3 (binary v0.2 with prompt planning-v0.4) and the first continuous requests (`benchmark/requests_continuous.yaml`: 10 requests on the Crohn and continuous PSCL examples) | done (10/27) | Claude Opus 5.5, effort high, run from a throwaway clone on the laptop (Rockfish has no Claude login): continuous 10/10 = 1.00 (median 45 s, 8 turns), binary 19/19 = 1.00 (median 41 s, 8 turns). Explanation step on both continuous example runs (executed on Rockfish, explained with `scripts/smoke_explain.py --run-dir`): verified, 50 and 54 numbers checked (docs/EVALUATION.md §3). CU02 expects NPP to be refused on continuous data and must change when NPP gains that endpoint |
| 4.7 | Held-out set: unseen scenario families + paraphrases, kept out of development | written 10/18, not run | `benchmark/held_out.yaml`: 15 requests (4 paraphrases, 3 in Chinese, 4 new request types incl. discount prior / test-then-pool / ESS-labelling / fixed-tau, 2 misleading, 2 unsupported); reserved for the final evaluation, never tuned against |
| 4.8 | Robustness tests: tool unavailable, failed fit, stale results after data change, altered prompts | done (10/18, except altered prompts) | tests/test_robustness.py: engine crash and timeout fail one configuration only (run continues, record written), missing R runtime reported, remote submission failure reported per configuration, tool exceptions returned to the agent, failing LLM backend yields an error trace; stale data is covered by the hash gate test. Altered-prompt sensitivity belongs with the held-out benchmark (4.7) |
| 4.9 | Result-explanation step: agent explains outputs with links to method docs; deterministic check that quoted numbers equal results | done (10/18) | `src/dynborrow/agent/explain.py`: ExplanationToolbox (get_results / get_method_doc / submit_explanation), `check_explanation` verifies every number at its quoted rounding (percent forms allowed, citation years ignored); submission rejected until verified (3 attempts, last kept flagged); `PlanningSession.explain()` / `explain_async()`; Results page card with badge. Live smoke (conflict example, 5 configurations, Claude Opus 5.5): verified on the first attempt, 49 numbers checked, 29 s (`scripts/smoke_explain.py`) |
| 4.10 | Reliability report: method eligibility, configuration accuracy, unsupported handling, documentation accuracy, correspondence | not started | after 4.6–4.9 |

## 5. Dashboard & exports (deliverable: working dashboard, reproducible exports)
| # | Task | Status | Notes |
|---|---|---|---|
| 5.1 | Data import (examples + JSON upload), validation, compatibility table | done | |
| 5.2 | Method catalogue view with documentation | done | |
| 5.3 | Plan preview, corrections, confirmation gate, agent trace | done | |
| 5.4 | Comparison views: forest plots (RD, p_control), weights with definitions, aligned table, provenance | done | |
| 5.5 | Exports: results JSON/CSV, plan, run record, reproduce.R | done (basic) | audit report (PDF/markdown) not started |
| 5.6 | Sensitivity controls (sliders for a0, robust weight, delta, alpha, alpha_max / Weibull scale, A) with re-run and invalidation when inputs change | done (10/18) | Results page card: pick a finished configuration and a parameter, slider range + grid size, re-runs a derived confirmed plan (same data hash) on the usual sites, shows RD / p_c curves with intervals and a table; result is marked stale when the main run changes |
| 5.7 | Participant-level import and PSCL diagnostic views | done (10/18) | multi-file upload (JSON + CSV kept together); Results page card with overlap / trimming / borrowed / worst-SMD tiles, PS histogram by group with stratum boundaries, SMD dot plot against the threshold, strata table; example plan adds PSCL (A = 80% of n_c) for participant-level datasets; remote runner now ships the participant file |
| 5.8 | Example runs packaged with provenance manifest (RBesT AS data source noted) | done (basic) | `examples/runs/` |
| 5.9 | Workflow value study: tasks, protocol, timing instrument, three arms (scripted R / manual dashboard / agent dashboard) | protocol ready 10/18 | team runs it itself: 3 x 3 Latin square over the three members, pre-committed gold plans, cross-rating, blind explanation rating; `docs/WORKFLOW_STUDY.md` + `docs/workflow_study/`; schedule the three sessions |
| 5.10 | Dashboard visual redesign: design system (theme.py: tokens, Bootstrap theme via Sass, pills, KPI tiles, stepper, timeline, callouts, empty states), page headers, interactive plotly charts (shinywidgets), data grid for results, method cards + structured documentation | done (10/18) | consistent with the kickoff deck's palette; checked page by page in the browser at 1440x900; Rockfish run + agent explanation exercised through the new UI |

## 5b. Cluster execution and backups (added 2026-10-18)
| # | Task | Status | Notes |
|---|---|---|---|
| 5b.1 | Remote execution on Rockfish: job scripts, tar-over-ssh sync, RockfishRunner (submit/poll/fetch, provenance), engine sites, Mac default = rockfish | done | `scripts/smoke_remote.py` 2026-10-18: run `20261018T110435-a2e1ff`, NO_BORROW / PP_FIXED / RMAP 3/3 ok in 89 s, provenance carries slurm job id + node; dashboard restarted with the Rockfish default |
| 5b.2 | Cluster R library (own renv library under /scratch4; CmdStan 2.40 installed; cmdstanr 0.9.0, hdbayes 0.2.0, psborrow2 0.0.5.1) | done | job 32153274 completed 2026-10-18 (15 min); first two attempts failed (no cmake; MAKEFLAGS jobserver clash). Full suite with Stan on the cluster: `rockfish/run_tests.slurm`; latest `setup_env.slurm` rerun (job 32161062, 14:27, adds bayesDP + 4 deps): 608 passed / 0 failed incl. the psborrow2 cross-check and the bayesDP cross-check |
| 5b.3 | Daily Time-Machine-style snapshots of /scratch4/yxu70/qgao13 into ~/backups (14 kept) | done | self-resubmitting job `bd_backup`; first snapshot verified (604 files) |
| 5b.4 | Dashboard: non-blocking remote runs (queued state, refresh) | done (code) | `execute_async` + 5 s polling since f7a7dc3; verified with forced-local runs; a remote run clicked through the dashboard still to be exercised |
| 5b.5 | Site availability check: refuse at execution time when a configuration is routed to `rockfish` and the cluster is not usable from this machine | done | 10/18: `_check_sites` in runner.run_plan (ssh probe + project/library check, message names the env vars; `DYNBORROW_SKIP_SITE_CHECK=1` disables); test in tests/test_engine_roundtrip.py |
| 5b.6 | Cluster scripts usable by every member of group yxu70 from their own clone (`rockfish/env.sh`: project = submit dir, scratch = /scratch4/yxu70/$USER, conda or module R, shared CmdStan; teammate section in rockfish/README.md) | done | Steve's route re-verified 10/18 (run_tests 13/13, runner smoke 2/2); teammate route verified from scratch in a clean directory with the module R and an empty cache: job 32158332, 46 min incl. the full suite, 543 passed / 0 failed (rstan + psborrow2 via the shared CmdStan) |

## 6. Reproducibility & reporting (deliverable: code, lockfiles, evaluation report)
| # | Task | Status | Notes |
|---|---|---|---|
| 6.1 | renv.lock; uv-managed Python env | done | `uv.lock` committed 10/18 (119 packages) |
| 6.2 | Evaluation report separating statistical, agent and workflow results | skeleton with real numbers 10/18 | `docs/EVALUATION.md`: numerical correctness table, OC grid table + readings, benchmark rounds + explanation step; workflow section empty until the pilot; held-out run and Gemini test still to add |
| 6.3 | Final presentation + written report | not started | |

## 7. Code base per method and cross-method comparison (added 2026-10-19 after the group meeting)
Prof. Xu: one folder per method with the actual code in it, confirmed to exist and run; code vendored, not fetched at run time; drop unpopular methods; Steve focuses on the agent, Lang Lang + Sijia on the method collection, an undergraduate on the simple gaps. Yao Zhao's checklist (`codebase/Dynamic_Borrowing_Task_Checklist.xlsx`) orders the work: 1 organise code, 2 metadata, 3 hyperparameter guides, 4 three to five validated reproducible runs per method, 5 MCP tools / skills per method, 6 the agentic flow.
| # | Task | Status | Notes |
|---|---|---|---|
| 7.1 | `codebase/` layout, status vocabulary (Yao's four columns + two document columns), `status.json` schema, smoke-test helper | done (10/19) | `codebase/README.md`, `codebase/smoke_env.R`; Mac rule: no compilation, CRAN binaries + pure-R snapshots only |
| 7.2 | Snapshot every package / author repository used by the review (45, 66 MB, no `.git`, files > 1.5 MB and job logs excluded, SOURCE.md per snapshot) + exact-version CRAN tarballs of the 10 engine packages with SHA-256 manifest | done (10/19) | `scripts/vendor_packages.py`, `scripts/vendor_cran_tarballs.py`, `codebase/packages/INDEX.csv`, `codebase/VENDORING.md` (audit: renv out-of-sync only for cmdstanr / psborrow2, which need CmdStan; RBesT and psrwe snapshots older than the lockfile versions, tarballs hold the pinned ones) |
| 7.3 | Round 1 (Yao task 1 + skeletons of 2–4): one folder per kept row (24: A1–A3b, A4–A7, A8–A8c, A10, A11, A14, A15, B1–B6, B8–B10) with README, smoke_test.R + smoke_result.json, status.json, METADATA.md / HYPERPARAMS.md drafts, runs/README.md | done (10/19, five Opus 5.5 agents) | smoke `ok` on the Mac for 20 rows; `needs CmdStan` A10, A15 (hdbayes) and the primary engines of A4 / B5; no implementation anywhere for A8 elastic prior and A8b calibrated power prior. Findings (review-table corrections, 8 upstream package defects, one engine bug fixed) in `codebase/ROUND1_FINDINGS.md` |
| 7.4 | Parked rows kept findable: A3d, A12, A13, A16 (ABB, waiting on the authors), B7, B11, B12 | done | `codebase/parked/README.md`; their snapshots stay in `codebase/packages/` with scope = parked |
| 7.5 | Shared checklist table assembled from status.json | done (10/19) | `scripts/build_checklist.py` → `codebase/CHECKLIST.csv` / `.xlsx` (one row per method, parked rows appended) |
| 7.6 | Cross-method comparison currency (Prof. Xu: every method must report ESS): ELIR ESS of the effective control prior, borrowed ESS and fraction on the no-borrowing → full-pooling scale, Box prior-predictive tail of the current control count (R, per configuration), anchor positions of estimate / decision probability / precision / ESS (Python, per run); in the result schema, the run record, the explanation facts and the results grid | done (10/19) | `engines/R/21_comparison_metrics.R`, `src/dynborrow/compare.py`, `test-comparison.R` (45 assertions), `tests/test_compare.py`; every engine with a Beta-mixture effective prior reports it (NPP engines and test-then-pool gained `control_prior_mixture`); COMMENSURATE reports "not comparable" (needs a second fit without current controls) |
| 7.7 | Round 2 (Sijia / Lang Lang): per row keep one implementation, move the smoke-test checks into `runs/<k>/` with expected values (Yao task 4), run the smoke tests that need CmdStan (Rockfish or any computer with CmdStan), fill the continuous endpoint | not started | start from `CHECKLIST.csv` and the TODO lists in each `methods/<row>/README.md`; Rockfish: own clone (`git pull`), then `Rscript codebase/methods/<row>/smoke_test.R` under `rockfish/env.sh`. The platform side of the continuous endpoint for A1, A5, A8c and B2 was done on 10/26 (task 2.13); what is left there is per-row (historicalborrow smoke check, SAM Table 2, PSCL continuous OCs) |
| 7.8 | Students / undergraduate: implement A8 elastic prior (binary first, validate against Jiang 2023 Table 2), A8b calibrated power prior, rMAP survival (Roychoudhury 2020 WinBUGS → JAGS), SAM PWE/Weibull | not started | specifications and acceptance targets in `codebase/methods/A8_elastic_prior/README.md`, `A8b_calibrated_pp/README.md`, `A5_rmap/README.md`, `A8c_sam/README.md` |
| 7.9 | Agent (Steve): per-method MCP tools / skills (Yao task 5) and the query → skill → tool → result flow (task 6) on top of the ready engines; explanation step already reads the comparison block | not started | design notes to write first: what is deterministic vs. reasoned, design (simulated internal data) vs. analysis, endpoint routing |
