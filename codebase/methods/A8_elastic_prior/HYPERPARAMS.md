# A8 Elastic prior — hyperparameter guide (as specified in Jiang, Nie & Yuan 2023; the settings of the scripts in `code/` are at the end)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

| hyperparameter | meaning | paper's value | how the paper chooses it | when to change |
|---|---|---|---|---|
| δ | clinically significant difference between θ_c and θ_h; defines the incongruent scenarios of the calibration | binary 0.24; normal 1 (σ = 1); survival exp(1) on the HR scale; elastic MAP 1 | elicited from subject-matter experts (§2.1.2 step 1); must be large enough for T to separate it from 0 at the given n | larger δ → more borrowing and more type I inflation |
| elastic function form | logistic g(T) = 1/(1 + exp(a + b log T)); generalized logistic with exponent c on log T; step g = 1{T ≤ T_q0} | EP1 = logistic, EP2 = step | step "recommended for practical use" (§2.1.2) | logistic for smoother borrowing |
| a, b (logistic) | location and slope of g on log T; b > 0 | per scenario (not reported) | closed form from eq. (3) given T_q0, T_q1, C1, C2 | recompute whenever n_c, n_h or D_h change |
| c (generalized logistic) | rate of change from borrowing to no borrowing | not used in the simulations | — | optional |
| C1, C2 | target g at T_q0 and T_q1 | 0.99, 0.01 ("e.g.") | fixed constants close to 1 and 0 | rarely |
| q0, q1 | percentiles of T under congruence (q0) and incongruence (q1) defining the borrowing / no-borrowing regions | chosen by grid search | maximize utility U over {0.3, …, 0.9}² step 0.1 (SI Appendix A); step function: q0 only | — |
| w1, w2, η | utility U = ρ − w1·ψ − w2·(ψ − η)·1{ψ > η} | 1, 2, 0.1 | stated in §2.1.2 / §3.1 | w2 = ∞ caps type I error at η; customize to the application |
| R | number of simulated current-control datasets per calibration scenario | not stated | — | ≥ 10,000 recommended (choose so percentiles are stable) |
| congruence statistic T | scaled chi-square (binary), scaled abs(t) (normal), scaled log-rank (survival); each multiplied by max(n_c, n_h)^(−1/4) | as listed | needed for consistency (Theorem 1) | any statistic that → 0 under congruence and → ∞ otherwise |
| π0 | vague initial prior | binary Beta(α0, β0), "e.g. α0 = β0 = 0.1"; normal flat; survival Ga(0.1, 0.1) per interval | small values | sensitivity |
| PWE cutpoints | survival intervals | J = 3, cutpoints 16 and 28 (SI Appendix I) | not discussed | revisit the cutpoint convention after reproducing SI Table 1 |
| probability cutoff C | reject H0 if P(θ_t − θ_c > 0 \| data) > C | calibrated per method | 5% type I error under the null congruent scenario, 10,000 simulated trials | — |
| treatment-arm prior | vague, no borrowing | NP | — | — |

## Settings in the scripts (`code/`, reviewed 2026-11-10)

C1 = 0.99 and C2 = 0.01 everywhere; R = 50,000 calibration simulations; c = 1. The quantiles are the ones fixed in the
source code for the paper's designs; the grid search over (q0, q1) is not part of the scripts, so a new design needs new ones.

| script | delta | logistic: q0 (congruent), q1 (incongruent) | step: quantile of T under congruence | efficacy cutoff |
|---|---|---|---|---|
| `binary_calibrated.R` | 0.24 | 0.90, 0.10 | 0.91 | calibrated on 10,000 null trials: 0.9420 (EP1), 0.9443 (EP2) |
| `normal_optimized.R` | 1 | 0.95, 0.02 | 0.987 | the source's 0.918 |
| `normal_covariate_optimized.R` | 1, 0.2, 1.5 (outcome, binary covariate, continuous covariate) | 0.999, 0.001 | 0.999 | calibrated: 0.9189 (both); the source's 0.912 with `use_calibrated_cutoff <- FALSE` |
| `multiple_optimized.R` | 1 | 0.995, 0.03 | 0.99 | calibrated: 0.9180 (EMAP1), 0.9233 (EMAP2) |
| `survival_optimized.R` | hazard ratio exp(1) | 0.99, 0.05 | 0.995 | calibrated: 0.9708 (both); the source's was 0.922 |

`smoke_test.R` still records `not_run` (it predates the code).
