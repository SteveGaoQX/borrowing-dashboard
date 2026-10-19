# A8b Calibrated power prior — hyperparameter guide (as specified in Pan, Yuan & Xia 2017; no implementation exists)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| hyperparameter | meaning | paper's value | how the paper chooses it | when to change |
|---|---|---|---|---|
| γ_c | largest practically negligible difference between D and D0 (mean difference; for binary a "ratio or odds") | 0 (normal and binary simulations) | elicited; "the value that represents a practically negligible difference" | > 0 when small drifts should still be borrowed fully |
| γ̄_c | smallest difference regarded as clearly not congruent | 0.223 = log 1.25 (both endpoints) | biosimilarity margin (0.80/1.25 rule) | other margins in non-biosimilar settings |
| δ_c | target power parameter at S*(γ_c) | 0.98 in §2.2 ("e.g."); 0.99 in §4.1 simulations | constant close to 1 | — |
| δ̄_c | target power parameter at S*(γ̄_c) | 0.01 in §2.2; 0.001 in §4.1 | constant close to 0 | — |
| a, b | calibration-function parameters, b > 0 | Table 1 (normal): a = 13.83–15.92, b = 5.59–6.22 | closed form eqs. (7)–(8) from the two medians; least squares with > 2 (γ, δ) pairs | recompute when D0 or n changes |
| R | number of simulated current datasets per γ | not stated | — | choose so the medians are stable (≥ 10,000) |
| scale of S | max(m, n)^(1/4) · S_KS | as stated | needed for Theorem 1 | — |
| π0 | initial prior | not stated for the binary case (flat / vague) | — | Beta(1,1) as default, Jeffreys as sensitivity |
| design cutoffs C_f, C_s | futility / success cutoffs on the Bayesian biosimilarity index | normal 0.4 / 0.955; binary 0.8 / 0.96 | calibrated to 5% type I error at μ_T = ±0.223 (normal) or 0.4 / 0.625 (binary) | part of the §3 design, not of the prior |
| interim schedule | group-sequential looks | normal 80, 160, 240; binary 600, 1200, 1800 | design choice | — |

## Settings used in the smoke test

None — there is no implementation; `smoke_test.R` only records `not_run`.
