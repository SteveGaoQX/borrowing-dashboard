# A8b Calibrated power prior — proposed validated reproducible runs (task 4)

No implementation exists, so every run is **TODO**. Each will get `runs/<k>/` with input.json, params.json, seed,
expected.json, actual.json, CHECK.md.

1. **TODO — closed form (degenerate limits):** binary, x0/m = 20/80, x/n = 13/30, Beta(1,1): with δ forced to 1 the
   posterior equals Beta(1 + 33, 1 + 77) (full pooling); with δ = 0 it equals Beta(14, 18) (no borrowing). Tolerance 1e-12.
2. **TODO — calibration algebra:** for any (S*(γ_c), S*(γ̄_c)) the solved (a, b) satisfy g(S*(γ_c)) = δ_c and
   g(S*(γ̄_c)) = δ̄_c to 1e-12; and for 0/1 data the KS statistic equals |p̂0 − p̂| (compare with `stats::ks.test`).
3. **TODO — Pan Table 3, binary, scenario 1 (congruent):** μ0 = 0.5, m = 600, μ_R = 0.5, max n 1800 with interims at 600 and
   1200, γ_c = 0, γ̄_c = 0.223, δ_c = 0.99, δ̄_c = 0.001, C_f = 0.8, C_s = 0.96, 10,000 trials. Expected CPP power at
   μ_T = 0.4 / 0.45 / 0.5 / 0.565 / 0.625: 0.05 / 0.711 / 0.966 / 0.718 / 0.05 (average n 359.58 / 430.68 / 352.92 / 425.52 /
   360.60). Tolerance 3·√(2p(1 − p)/10,000). Also decides the γ-scale ambiguity.
4. **TODO — Pan Table 3, binary, scenario 2 (conflict):** μ0 = 0.2, m = 600, otherwise as run 3. Expected CPP: 0.05 / 0.612 /
   0.935 / 0.588 / 0.046 — close to no borrowing (NB 0.045 / 0.615 / 0.939 / 0.589 / 0.05), while the random-δ PP gives
   0.152 / 0.66 / 0.820 / 0.416 / 0.018.
5. **TODO — second implementation:** once A8 exists, the elastic power prior of Jiang et al. 2023 (arXiv Appendix K1) with
   T = scaled KS and the same (a, b) must give the same δ and posterior to 1e-10 on run 1's data.

Not proposed as a hard target: Table 1's (a, b) — a scratch back-calculation could not reproduce b ≈ 6.2 (README, Ambiguities).
