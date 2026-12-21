# Status

Agent/UI migration updated 2026-11-15; numerical validation entries retain their original dates.

See the [agent framework update and collaborator handoff](updates/2026-11-15-agent-framework-update.md) for the implemented architecture, scope, and current verification limits.

| Deliverable | State |
|---|---|
| Repository, schemas (dataset / plan / result), method register (21 entries, 12 ready, including SURV_EXNEX) | current registry snapshot 2026-11-15; see the register for endpoint and engine restrictions |
| R engines: NO_BORROW, FULL_POOL, PP_FIXED (analytic + BayesPPD), NPP (quadrature + BayesPPD + NPP), RMAP (RBesT), SAM (SAMprior), PSCL (psrwe) | done, 492 testthat assertions |
| Reference runs: RBesT vignette reproduced; BayesPPD/NPP vs quadrature; SAM vs paper formula; Python/R cross-check | done |
| Python orchestrator: gates, provenance, run records, plan/execution correspondence | done, 19 pytest |
| Planning/explanation agents: LangChain tool loops + LangGraph lifecycle | Codex / Claude Code subscription chat-model bridge; statistical tools, workspace read/write/edit, external Python tools, configurable MCP; local statistics MCP server; dashboard review and engine gates preserved |
| Agent benchmark: 19 annotated requests (v0.2) + scorer + runner | round 1 10/17 (18 requests, 0.94; re-scored 1.00 after scorer/annotation fixes); round 2 10/18 after COMMENSURATE became ready: 19/19 = 1.00, median 45 s / 8 turns (`benchmark/runs/20261018T112131-claude/summary.json`); held-out set not started |
| Dashboard (Shiny for Python): data, methods, plan preview/confirm, results, export; upload from a CSV template (2026-11-18); the planning agent starts from the platform's recommended plan | working end to end (run 20261017T201400) |
| Operating characteristics simulator (in-process R) + demo: 6 scenarios, 500 reps (rMAP 100) | done (examples/oc_demo, docs/figures/oc_demo.png) |
| PSCL (psrwe) covariate route + diagnostics | done: participant-level generator, adapter, diagnostics, validation vs independent implementation; register status ready; OC simulation done (examples/oc_demo_pscl/FINDINGS.md: bias removed under measured imbalance; unmeasured drift passes through, type I up to 0.25); dashboard views (5.7) still open |
| PS_SAM (PS-integrated SAM prior, SAMprior) | done 10/27: binary and continuous, participant-level data; 1.2 (12/18, Steve: follow the paper and the authors' code): binary prior with the paper's Beta(1, 1), continuous vague component SAMprior's unit-information, continuous delta required; PS-step defaults = the RWD_lang setup (recorded in codebase/methods/B4_ps_sam/HYPERPARAMS.md, docs/design/PS_SAM.md); PS prior vs independent recomputation, SAM weight vs closed-form LRT, package calls, RWD_lang's own block reproduced on its data (test-ps-sam.R, tests/test_ps_sam.py); PS diagnostics card on the Results page; OC simulated 10/27 (examples/oc_demo_ps_sam/FINDINGS.md: intervals too narrow with prognostic covariates even when sources agree, continuous type I 0.077 at the default trim; among tested drifts, type I highest around delta, up to 0.233; default trim fails with 12:1 external controls) |
| COMMENSURATE (hierarchical commensurate prior, psborrow2 formulation) | done: own Stan program (rstan) + psborrow2/CmdStan cross-check engine; agreement on concordant and conflicting data (Rockfish job 32154842, 2026-10-18); status ready; executes on Rockfish by default (the Mac does not compile Stan) |
| DISCOUNT_PRIOR (Bayesian discount prior, bayesDP formulation) | done: analytic engine (exact p_hat by quadrature, conjugate posterior) + bayesDP cross-check engine; agreement on three histories x two discount functions; fixed-alpha limits equal PP_FIXED; status ready (2026-10-18) |
| OC full grid (task 3.4) | done 10/18: 40 scenarios x 1000 replicates x 9 configurations on Rockfish (array job, ~1 h wall); CSV, figures and headline table in docs/EVALUATION.md |
| Code base per method (Prof. Xu, 2026-10-19): `codebase/methods/<row>/` for 24 rows with vendored code, smoke tests, status.json, metadata / hyperparameter drafts; 45 source snapshots + 10 pinned CRAN tarballs; shared checklist | round 1 done 10/19 (20 rows run on the Mac, 2 need CmdStan (Rockfish or any computer with CmdStan), 2 have no implementation anywhere); see docs/TASKS.md §7 and codebase/ROUND1_FINDINGS.md |
| Cross-method comparison currency: ELIR ESS of the effective control prior, borrowed fraction (0 = no borrowing, 1 = full pooling), Box prior-predictive tail, anchor positions | done 10/19 for every engine with a Beta-mixture effective prior; in results, run records, explanation facts and the results grid |
| Continuous integration | workflow written (`.github/workflows/ci.yml`), not yet run on GitHub |
| Kickoff slides (due 2026-10-20 15:00 ET) | outline in docs/slides/outline.md |
