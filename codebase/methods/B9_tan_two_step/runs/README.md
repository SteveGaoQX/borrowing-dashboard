# B9 — proposed validated reproducible runs (task 4)

Each run gets its own subfolder `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md
(codebase/README.md). None has been assembled here yet.

| # | run | input | seed / hyperparameters | trusted reference | tolerance | status |
|---|---|---|---|---|---|---|
| 1 | MDS-1 M6_TAN, 25 replicates × {null, alt, congruent} | `stat_ai/master_dataset/data/mds1_ipd_<setting>.rds` (View B: time, event, A, E) | no randomness; c = 10, α = 0.025 one-sided, τ = 24, exponential both steps | MDS-1 reference answers + analytic truth (`truth/mds1_truth.csv`: `tan_step1_limit`, `loghr_exponential_unadj`); independent re-implementation matched all 22 columns in strict mode | `reference/tolerances.csv` (M6_TAN rows; e.g. β_ext exact, w rel 1e-9) | dropped 2026-12-18: exponential version removed (Steve: Cox only) |
| 2 | Closed form vs numerical fit | the smoke-test simulator, 20 seeds | c = 10 | `glm(event ~ Z, poisson, offset = log(time), weights = w)` and `survreg(dist = "exponential", weights = w)` | β abs 1e-8, SE rel 1e-6 | dropped 2026-12-18: exponential version removed (Steve: Cox only) |
| 3 | Paper anchors (Fig. 2b / text) | Web Appendix C DGP: λ0 = 0.043, p_lost = 0.05, w_down = 0.6, d_target = 655, accrual 34/month, n as in Table 3 | c = 8.25, α = 0.025 one-sided, ≥ 1000 reps per scenario, fixed seed | paper: power 0.885 at no bias; maximum type I error 0.097 over the bias range | MC error (±0.01 at 1000 reps for power ≈ 0.885) | TODO — the review table says a Rockfish run reproduced these on 2026-09-15; script/output not found on this Mac (task T3-8 in platform_todo_detail.md) |
| 4 | Degenerate limits (Cox) | smoke-test simulator | c = 0 (w ≡ 1); a c giving w ≈ 1e-8 (not c = 1e6: w underflows to 0 and coxph rejects zero weights) | c = 0: unweighted `coxph(~ Z)` on all patients (full pooling). No-borrowing limit: `coxph(~ Z)` with the external rows dropped | c = 0: abs 1e-10; w ≈ 1e-8: abs 1e-6 | TODO |
| 5 | Exponential vs Cox variant | MDS-1 alt setting, 150 reps | c = 10; Cox with `robust = FALSE` | each other (agreement measured in adapters/M6_TAN.md: mean β_h −0.367 vs −0.372, rejection 0.780 vs 0.773 on 150 alt reps) | report, not pass/fail | dropped 2026-12-18: exponential version removed (Steve: Cox only) |
