# Source of the code in this folder

Five R scripts pushed by Zhenyu Tan (GitHub `ztan14`, the undergraduate Prof. Xu assigned to this method) on 2026-11-05,
commit `8764cc1`. Each file's header says what it contains and how it differs from the code it started from. Per those
headers the scripts are rewrites of the R code that accompanies the elastic prior paper (Jiang et al. 2023): the posterior
formulas are kept, the code is sped up, the efficacy cutoffs are recalibrated, and a few defects of the original code are
repaired. The original code itself is not stored here.

| File | Endpoint | What its header says |
|---|---|---|
| `binary_calibrated.R` | binary | EP1 (logistic elastic function) and EP2 (step function), with the calibration of the tuning parameters a and b |
| `normal_optimized.R` | continuous | EP1 / EP2 for a normal endpoint |
| `normal_covariate_optimized.R` | continuous with covariates | EPC1 / EPC2; efficacy cutoffs calibrated on 10,000 null trials and kept for the eight rows of the supplement's Table 2 |
| `multiple_optimized.R` | several historical studies | elastic MAP (EMAP1 / EMAP2); needs LaplacesDemon, R2jags and JAGS; "exact published-table reproduction is not established" |
| `survival_optimized.R` | survival | the piecewise exponential version; two repairs of the original code; "published numerical results not exactly reproduced" |

Not in the repository yet (2026-11-10): the numbers of the reproductions (`runs/`, targets in `runs/README.md`), a
`smoke_test.R` that calls these scripts, and the platform engine. Nobody on Steve's side has run the scripts yet. Status and
to-dos: `status.json` in the parent folder (the checklist row A8).
