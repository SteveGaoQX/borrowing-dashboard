# A14 Test-then-pool — hyperparameter guide (in-house `engine_test_then_pool`, borrowengines 0.1.0)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| hyperparameter | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `alpha_test` | size of the equality test between current and historical control rates; pool if p > alpha_test | 0.05 | Viele et al. show 0.20, 0.10, 0.05, 0.01; choose by the type I error inflation one is willing to tolerate near the historical rate (exact enumeration over the true control rate) | larger → pools less often (closer to separate analysis); smaller → pools more often (closer to full pooling); 0 = always pool, 1 = never pool |
| `test` | `"chisq"` (Pearson, no continuity correction) or `"fisher"` (exact, two-sided) | `"chisq"` | Fisher reproduces Viele et al. 2014's stated pooling region; chi-square is slightly less conservative | use `"fisher"` to reproduce Viele; chi-square for large samples |
| `credible_level` (execution) | level of the Wilson / Newcombe confidence intervals (name kept for schema compatibility) | 0.95 | 0.95 | — |
| decision rules (`rules`) | one-sided Wald z-tests on p_control, p_treatment or risk_difference against a threshold | none | as the protocol's primary test | — |

There is no prior. The historical studies are summed into one cohort before testing.

## Settings used in the smoke test

Historical 20/80 (one study), control 13/30, treatment 18/30; `alpha_test = 0.05` with `test = "chisq"` and `"fisher"`,
plus `alpha_test = 0.10` with `"chisq"`; intervals at 0.95; seed 20261019 (only the ElasticIntegrative probe draws random
numbers). Viele region check: historical 65/100, current control x/200 for x = 0…200 (treatment 100/200, irrelevant to the
pooling decision), `alpha_test = 0.10`, both tests. ElasticIntegrative probe: `elasticHTE(outcome.type = "bin",
outcome.model = Y ~ A, ps.model = A ~ 1, n.pert = 20, n.gamma = 50, n.boot = 20)` — reduced resampling sizes, smoke only.
