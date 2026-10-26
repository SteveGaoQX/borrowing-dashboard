# B10 — proposed validated reproducible runs (task 4)

Each run gets `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md. None assembled yet.

| # | run | input | seed / hyperparameters | trusted reference | tolerance | status |
|---|---|---|---|---|---|---|
| 1 | MDS-1 M8_srEC (survival), 25 replicates × settings | `stat_ai/master_dataset/data/mds1_ipd_<setting>.rds` (View B; X1–X4; four external studies pooled) | pinned in `adapters/M8_srEC.md`: k_grid = seq(2, 24, 2), τ = 24, X.pred.* = X1–X4 (+A for events), no prob_A, point estimates only | MDS-1 reference answers `reference/answers/M8_srEC.csv` + truth `truth/mds1_truth.json` | `reference/tolerances.csv` (M8 rows) | **exists:** `stat_ai/master_dataset/reference/run_M8_srEC.R` (same srEC_Surv 2.0 code, so it checks reproducibility; the truth comparison is the substantive check). TODO: copy into `runs/1/` |
| 2 | Two code bases, continuous | smoke-test continuous data + `selectiveToy` (v0.5) + README Example 1 (2.0), 20 seeds | `method = "glm"`, caret CV seeds fixed | Gaochenyin 2.0 vs IntegrativeStats 0.5 | 1e-10 on estimates and SEs; identical selected sets | partially exists: smoke test, one seed, max diff 1.2e-15, same set. TODO: formal run |
| 3 | Paper table, continuous | Gao et al. 2025 Biometrika simulation design (one cell) | as in the paper | the paper's reported bias / SE / coverage for that cell | MC error | TODO |
| 4 | Paper table, survival | Gao et al. ICML 2025 simulation design (one cell), README Example 2 DGP as a start | k_grid as in the paper; bootstrap B = 50 | the paper's reported RMST bias / coverage | MC error | TODO — needs Rockfish (≈ 25–36 s per fit × 51 fits per replicate at MDS-1 size) |
| 5 | Conformal selective borrowing + FRT | intFRT `lungcancer` data (`lungcancer_truth` ships with the package) | `CfAIPW`, gamma.select from `compute_ada_gamma`, n.fisher = 5000, fixed seed | `lungcancer_truth` and the intFRT vignette numbers | MC error of the FRT | TODO |
