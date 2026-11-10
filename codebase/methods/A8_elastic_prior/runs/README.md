# A8 Elastic prior — proposed validated reproducible runs (task 4): the paper's own simulation table rows

Status 2026-11-10: Zhenyu Tan's scripts (`code/`, commit 8764cc1) were rerun in full on Rockfish and compared with the
paper's tables: the rejection rates of the elastic methods (EP1 / EP2, EMAP1 / EMAP2, EPC1 / EPC2) in all eight scenarios,
against the tolerance below; their PESS is listed without an acceptance rule. The comparator columns of the paper (NP, CP1,
CP2, PP, the mixture priors) are not computed by the scripts. Each folder holds `expected.csv` (the paper), `actual*.csv` (the script's result table),
`session*.txt` (R and package versions, cutoffs, run time) and `CHECK.md` (cell-by-cell differences against the tolerance).

| folder | table | result |
|---|---|---|
| `1_binary_table2/` | main text Table 2 | 16 of 16 rejection rates within tolerance |
| `2_normal_table1/` | main text Table 1 | 16 of 16 |
| `3_survival_si_table1/` | SI Table 1 | in part: with the script's calibrated cutoff 0.9708, 8 of 16 (scenarios 1-4 agree, 5-8 do not); with the source's 0.922, 10 of 16 (3 and 5-8 agree; the type I error in scenario 1 is 12.9%, the power in 2 and 4 too high) |
| `4_multiple_table3/` | main text Table 3 | 15 of 16; type I error 4.34% / 4.40% against 5.18% / 5.37% |
| `5_covariate_si_table2/` | SI Table 2 | source cutoff 0.912: 16 of 16; calibrated cutoffs: see its CHECK.md |

Not done: the degenerate checks at the end of this file. The table below is the original list of acceptance targets
(written 2026-10-19, before any code existed; `platform_todo_detail.md` T5-1/2/3); its five rows are covered by folders
1 to 3 above, which compare all eight scenarios, not only the rows listed here.

Common rules (paper §3.1): D_h generated once per scenario with ȳ_h ≈ θ_h (binary: x_h = n_h·θ_h exactly); treatment arm
vague prior; decision P(θ_t − θ_c > 0 | data) > C with C calibrated per method to 5% type I error in scenario 1 using 10,000
trials; 1000 trials per other scenario; utility w1 = 1, w2 = 2, η = 0.1; C1 = 0.99, C2 = 0.01. Tolerance, as every CHECK.md applies it:
|ours − paper| ≤ 3·√(2 p (1 − p)/N) on each rejection rate, p the paper's value, N = 10,000 in scenario 1 and 1,000 in the
other scenarios (about ±4 points at p = 0.9, ±0.9 points at a 5% type I error). The PESS is listed but not judged: the
scripts keep only its mean (the target written here on 2026-10-19 was 3 MC SE). Values are "% claiming efficacy (mean PESS)".

| run | source | endpoint / setting | scenario | expected EP1 (logistic) | expected EP2 (step) |
|---|---|---|---|---|---|
| 1 | main text Table 2 | binary, n_h = 100, n_c = 40, n_t = 80, θ_c = 0.4, δ = 0.24 | 1: θ_h = 0.4, θ_t = 0.4 (type I) and 2: θ_t = 0.6 (power) | 5.04 (92.4); 91.3 (92.4) | 4.97 (92.4); 90.8 (92.4) |
| 2 | main text Table 2 | same | 5: θ_h = 0.16, θ_t = 0.4 (type I, incongruent) and 6: θ_h = 0.10 | 10.3 (6.6); 7.0 (1.8) | 6.5 (3.10); 6.0 (0.20) |
| 3 | main text Table 2 | same | 7: θ_h = 0.6, θ_t = 0.55 and 8: θ_t = 0.6 (power, incongruent) | 48.4 (22.0); 67.6 (22.0) | 46.0 (21.2); 65.9 (21.2) |
| 4 | main text Table 1 | normal, n_h = 50, n_c = 25, n_t = 50, σ = 1, θ_c = 1, δ = 1 | 2: θ_h = 1, θ_t = 1.5 and 5: θ_h = 0, θ_t = 1 (type I) | 93.4 (48.9); 7.7 (0.3) | 93.6 (49.2); 7.3 (0.4) |
| 5 | SI Table 1 + Appendix I | survival PWE, n_h = 50, n_c = 25, n_t = 50, J = 3, cutpoints 16 and 28, hazards (0.01, 0.03, 0.02), δ = exp(1) | 2: φ_h = 1, φ_t = 1.65 and 5: φ_h = 0.37, φ_t = 1 (type I) | 92.7; 9.0 | 92.9; 9.0 |

Comparator columns in the same tables (NP, CP1, CP2, PP) give free cross-checks for other rows: e.g. Table 2 NP = 5.09 /
75.4 / 54.2 should be reproduced by the no-borrowing anchor exactly up to Monte Carlo error.

Degenerate checks to add to every run folder (closed form): g ≡ 1 equals full pooling (Beta(α0 + x_h + x_c, …)); g ≡ 0 —
define the limit first (see README "Ambiguities"); the calibration solution satisfies g(T_q0) = C1 and g(T_q1) = C2 to 1e-12.
