# Status

Updated 2026-10-17 (end of kickoff sprint day 1).

| Deliverable | State |
|---|---|
| Repository, schemas (dataset / plan / result), method register (20 entries, 6 ready) | done |
| R engines: NO_BORROW, FULL_POOL, PP_FIXED (analytic + BayesPPD), NPP (quadrature + BayesPPD + NPP), RMAP (RBesT), SAM (SAMprior) | done, 74 testthat assertions |
| Reference runs: RBesT vignette reproduced; BayesPPD/NPP vs quadrature; SAM vs paper formula; Python/R cross-check | done |
| Python orchestrator: gates, provenance, run records, plan/execution correspondence | done, 8 pytest |
| Planning agent: tools, system prompt, orchestrator, Claude SDK + Gemini backends | written; live run blocked (Claude CLI login expired; no Gemini key yet) |
| Agent benchmark: 18 annotated requests + scorer + runner | written; not yet run |
| Dashboard (Shiny for Python): data, methods, plan preview/confirm, results, export; example plan without agent | working end to end (run 20261017T201400) |
| Operating characteristics simulator (in-process R) + demo: 6 scenarios, 500 reps (rMAP 100) | done (examples/oc_demo, docs/figures/oc_demo.png) |
| PSCL (psrwe) covariate route + diagnostics | not started (status implementation_needed) |
| Kickoff slides (due 2026-10-20 15:00 ET) | outline in docs/slides/outline.md |
