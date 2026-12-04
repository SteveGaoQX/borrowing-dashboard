# B1 runs/1: psrwe_powerp with fixed power parameters against closed forms

Result: partly passed, 30 of 31 checks. For binary and continuous outcomes and A = 0, 40, 150, psrwe uses
a_s = min(1, A r_s / n0_s) exactly. Its stratum posterior means and SDs, the overall control mean and the treated arm
agree with the closed forms within 2.5 Monte Carlo SEs (limit 4).

Not passed: continuous outcome with A > 0 and a stratum with a_s = 0. psrwe_powerp stops with an error and gives no
posterior. `powerps.stan` sets that stratum's prior SD to SD0 / √(a_s n0) when a_s > 0 and to 0 when a_s = 0
(actual.json: 1.21, 0, 0, 0, 0), and `normal_lpdf` with SD 0 rejects every starting value. On R 4.3.3 Stan says
`normal_lpdf: Scale parameter[2] is 0`; on Cannon it says `no more scalars to read`. A stratum gets a_s = 0 whenever it
has fewer than `min_n0` (default 10) external patients, so this can happen with real data. Binary is not affected
(Beta(1, 1) there).

Closed forms: binary Beta(1 + a x0 + x1, 1 + a (n0 − x0) + n1 − x1). Continuous: powerps.stan takes
ybar0 ~ N(θ, SD0² / (a n0)) and y ~ N(θ, τ²) with τ ~ half-Cauchy(0, 2.5); θ | τ is normal, so the posterior is a
one-dimensional integral over τ (`post_cont` in common.R). SDs are judged with the SE of an SD from the ESS of
(θ − mean)², not of θ.

Data: examples/datasets synthetic_pscl_imbalanced_v1 (binary) and synthetic_pscl_continuous_imbalanced_v1 (150 current
patients, 50 controls; 300 external), 5 strata on the current controls, 4 chains × 4000 iterations, seed 11.

Rerun: `cd codebase/methods/B1_ps_pp/runs/1 && Rscript run.R` (about 5 min)
