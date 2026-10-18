# Status

Updated 2026-10-17 (end of kickoff sprint day 1).

| Deliverable | State |
|---|---|
| Repository, schemas (dataset / plan / result), method register (20 entries, 7 ready) | done |
| R engines: NO_BORROW, FULL_POOL, PP_FIXED (analytic + BayesPPD), NPP (quadrature + BayesPPD + NPP), RMAP (RBesT), SAM (SAMprior), PSCL (psrwe) | done, 492 testthat assertions |
| Reference runs: RBesT vignette reproduced; BayesPPD/NPP vs quadrature; SAM vs paper formula; Python/R cross-check | done |
| Python orchestrator: gates, provenance, run records, plan/execution correspondence | done, 19 pytest |
| Planning agent: tools, system prompt, orchestrator, Claude SDK + Gemini backends | written; live run blocked (Claude CLI login expired; no Gemini key yet) |
| Agent benchmark: 18 annotated requests + scorer + runner | written; not yet run |
| Dashboard (Shiny for Python): data, methods, plan preview/confirm, results, export; example plan without agent | working end to end (run 20261017T201400) |
| Operating characteristics simulator (in-process R) + demo: 6 scenarios, 500 reps (rMAP 100) | done (examples/oc_demo, docs/figures/oc_demo.png) |
| PSCL (psrwe) covariate route + diagnostics | done: participant-level generator, adapter, diagnostics, validation vs independent implementation; register status ready; OC simulation done (examples/oc_demo_pscl/FINDINGS.md: bias removed under measured imbalance; unmeasured drift passes through, type I up to 0.25); dashboard views (5.7) still open |
| Continuous integration | workflow written (`.github/workflows/ci.yml`), not yet run on GitHub |
| Kickoff slides (due 2026-10-20 15:00 ET) | outline in docs/slides/outline.md |
