# Status

Updated 2026-10-17 (kickoff sprint, evening).

| Deliverable | State |
|---|---|
| Repository, schemas (dataset / plan / result), method register (20 entries, 6 ready) | done |
| R engines: NO_BORROW, FULL_POOL, PP_FIXED (analytic + BayesPPD), NPP (quadrature + BayesPPD + NPP), RMAP (RBesT), SAM (SAMprior) | done, 74 testthat assertions passing |
| Reference runs: RBesT vignette reproduced; BayesPPD/NPP vs quadrature; SAM vs paper formula | done |
| Python orchestrator: gates (confirmed plan, hash match, status, params), provenance, run records | done, 8 pytest passing incl. R round trip |
| Planning agent (Claude SDK / Gemini backends, read-only tools, submit_plan) | in progress |
| Dashboard (Shiny for Python) | not started |
| Synthetic scenario generator | minimal (sim/scenarios.py); OC simulation runner not started |
| Agent benchmark (annotated requests) | in progress |
| PSCL (psrwe) covariate route + diagnostics | not started (status implementation_needed) |
| Kickoff slides (due 2026-10-20 15:00 ET) | not started |
