# B5 — proposed validated reproducible runs (task 4)

## Saved mathematical validation runs (2026-11-29)

| Run | Scope | Result |
|---|---|---|
| [1](1/CHECK.md) | Weighted survival likelihood, fixed-weight limits, Wald inference | 28 assertions; 25 required numerical checks pass |
| [2](2/CHECK.md) | Box compatibility, published KDE statements, transformations | 27 assertions; 27 required checks pass; 1 of 10 separate accuracy targets missed |
| [3](3/CHECK.md) | Terminal censoring and three adaptive fixtures | 31 assertions; 21 required checks pass (2 from the short external follow-up test) |
| [4](4/CHECK.md) | RMST, time scale and row-order invariance | 21 assertions; 20 required checks pass |

Total: 119 assertions (with the no-censoring stop test and the short external follow-up test), 93 required numerical checks, and 10 additional KDE
accuracy diagnostics. The missed diagnostic is saved as failed; overall method
status remains partially validated. The settings and seeds of every case are in each run's params.json (`cases`).
Re-run: `Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R`.

## Legacy proposed studies, not completed by the checks above

The following study numbers are historical proposal labels, not the saved folder numbers above.
MDS-1 concordance and paper OC reproduction remain pending.

| # | run | input | seed / hyperparameters | trusted reference | tolerance | status |
|---|---|---|---|---|---|---|
| 1 | MDS-1 M5_CWPP, 25 replicates × settings | `stat_ai/master_dataset/data/mds1_ipd_<setting>.rds` (View B; age = 65 + 9·X1, sex2 = X4) | pinned in `adapters/M5_CWPP.md`: K = 2, cut 12 months, M = 10, p = 3, t = 0.95, seeds 5000000 + 1000·rep + {1, 2} | MDS-1 reference answers `reference/answers/M5_CWPP.csv` | `reference/tolerances.csv` (M5 rows: deterministic columns rel 1e-8; a0-dependent columns MC-aware) | **exists:** `stat_ai/master_dataset/reference/run_M5_CWPP.R` (in-house re-implementation of the GitHub version, closed-form Box p). TODO: run the *supplement* code on the same data and compare — expected to differ by the documented version differences (rotate3 form, t grid, censoring partition), so a concordance table, not a pass/fail |
| 2 | Paper table cell | authors' DGP (supplement 02A-data-gen.R, `args_model-2022.RData`), one design cell, 500 reps (= idx_samp) | supplement defaults (p = 3, t = 0.99), seeds as in 02-full-sims.R | the paper's reported type I error / power / bias for that cell (Biometrics §3 tables/figures) | MC error at 500 reps | TODO — one cell is feasible on the Mac (≈ 1.3 s per replicate in the smoke test, so ≈ 11 min); the full grid needs Rockfish (authors: 2400-job SLURM array, batch.sh) |
| 3 | Degenerate weights | smoke-test cell 18 | force a0 ≡ 1 and a0 ≡ 0 | `HR_1` / `HR_0` fixed-weight fits from the same script, and an unweighted `glm(poisson)` on pooled / trial-only rows | abs 1e-10 | TODO |
| 4 | Box p-value vs closed form | exponential predictive, 1 interval | 1e4 draws, ks::kde | closed-form Box p-value of the MDS-1 reference (`box_p_exp`, uniroot) | abs 0.01 per row (KDE + MC error) | TODO |
| 5 | Stan comparator | smoke-test cells 18 and 21 | run_com = TRUE, 2 chains × (500 + 2500), seed as authors | com_cauchy posterior mean of γ vs the weighted-GLM a0 = 1 fit (full borrowing) and a0 = 0 fit (no borrowing): expected to lie between them (sanity check, not a theorem) | qualitative + MCSE | TODO — Rockfish |
