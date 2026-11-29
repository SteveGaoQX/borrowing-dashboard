# A8c SAM prior — proposed validated reproducible runs (task 4)

## Saved run

- [1: exponential survival mathematics](1/CHECK.md), 2026-11-29: six test groups,
  413 passing assertions, 384 numerical comparisons and 11 end-to-end scenarios.
  References are independent likelihood calculations, Gamma conjugacy, raw
  numerical integration and exact Beta-CDF probabilities. Includes saved evidence
  of the prototype's two numerical failures and their repairs.
  Re-run: `Rscript --vanilla codebase/methods/A8c_sam/run_survival_validation.R`.

## Previously proposed runs

Each run gets its own folder `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md.
The binary checks below remain saved elsewhere; items marked "exists:" need copying in.
Run 1 is now occupied by the independent survival mathematics checks above.

1. **exists:** `engines/tests/testthat/test-package-engines.R` — "SAM weight falls under conflict and the engine
   reproduces SAMprior::SAM_weight". Input: historical 40/100, current control 12/30 (and 3/30), δ = 0.15, Beta(1,1).
   Reference: paper LRT formula / SAMprior; tolerance 1e-10. Re-run 2026-10-19: pass.
2. **exists:** `engines/tests/testthat/test-reference-runs.R` — "SAM engine posterior equals the conjugate mixture update
   of its own prior" (same input; δ = 0.15 and 0.9). Reference: hand-coded conjugate update; tolerance 1e-8. Re-run 2026-10-19: pass.
3. **exists (outside this repo):** MDS-1 M1_SAM — `/Users/stevegao/Documents/Codex/stat_ai/master_dataset/reference/run_M1_SAM.R`,
   inputs `data/mds1_counts.csv` + `data/mds1_map_priors.csv`, hyperparameters in `adapters/M1_SAM.md` (δ = 0.10, LRT,
   Beta(1,1), MAP π₁, C = 0.975), expected `reference/answers/M1_SAM.csv`, tolerances `reference/tolerances.csv`
   (checker `check_submission.R`). Second implementation: independent base-R rewrite matched all 16 quantities (worst 1.7e-5).
   TODO: copy into a new numbered run folder with a CHECK.md.
4. **TODO (partly exists):** SAM paper Table 1, Case 1 (binary, θ_h = 0.4, n_h = 300, n = 150, n_t = 300, δ = 0.10,
   Beta(1,1), cutoff calibrated to 5% under congruence, 2000 replicates in the paper). A base-R exact-enumeration
   reproduction exists (`stat_ai/workspace 2/RDB_001_…/workspace/outputs/codes/reproduce_sam_table1_case1.R`, all eight
   cells within 0.0115). TODO: rerun through SAMprior (`eval_oc_bin_2arm` / `calibrate_cutoff_bin_2arm`), fixed seed,
   tolerance = 3 Monte Carlo SE of the paper's 2000 replicates.
5. **TODO:** Supporting Information Table S4 (exponential survival): λ_h = 1, n = n_h = 50, n_t = 100, δ = 0.4, 2000
   replicates, all eight scenarios on type I error and power (`platform_todo_detail.md` T3-3). Use `SAM_weight.gammaMix`
   with `nf.prior = mixgamma(c(1, 0.1, 0.1), likelihood = "exp")` to match the SI, and report the package default too.
