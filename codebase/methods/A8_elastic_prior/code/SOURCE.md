# Source of the code in this folder

Five R scripts pushed by Zhenyu Tan (GitHub `ztan14`, the undergraduate Prof. Xu assigned to this method) on 2026-11-05,
commit `8764cc1`. Per their headers they start from the R code that accompanies the elastic prior paper (Jiang et al.
2023); what each one changed differs, and each header lists it. The original code itself is not stored here.

| File | Endpoint | What changed from the original, per the file's header |
|---|---|---|
| `binary_calibrated.R` | binary, EP1 (logistic elastic function) and EP2 (step function) | the original calculations are unchanged; added: a calibration of the efficacy cutoff on 10,000 null trials with seeds separate from the evaluation |
| `normal_optimized.R` | continuous, EP1 / EP2 | the original formulas and the cutoff 0.918 are kept; only faster (C code that draws R's own random numbers in the original order); all eight scenarios of Table 1 |
| `normal_covariate_optimized.R` | continuous with covariates, EPC1 / EPC2 | the original posterior formulas are kept, including the variance update `nc*var(xc)`; faster; efficacy cutoffs calibrated on 10,000 null trials and used for the eight rows of the supplement's Table 2 when `use_calibrated_cutoff` is TRUE (the default); FALSE, or `A8_USE_CALIBRATED_CUTOFF=0` in the environment, evaluates with the source cutoff 0.912. **This switch was added in the 2026-11-10 review**: as pushed, the script computed and printed the calibrated cutoffs but evaluated with the literal 0.912 |
| `multiple_optimized.R` | several historical studies, elastic MAP (EMAP1 / EMAP2); needs LaplacesDemon, R2jags and JAGS | **the posterior changes by default**: the variance update `nc*var(xc)` becomes `(nc-1)*var(xc)` (`correct_variance <- FALSE` restores the original); cutoffs calibrated on 10,000 null trials; the MAP PESS is computed instead of the hard-coded 29.41; scenarios 3-8 added by shifting the historical data; "exact published-table reproduction is not established" |
| `survival_optimized.R` | survival, piecewise exponential hazards; the simulated event times are not censored | the posterior formulas are kept; two repairs (an undefined global `n0`; the values EP2's no-borrowing branch passes on); cutoffs calibrated for EP1 / EP2 under scenario 1; "published numerical results not exactly reproduced" |

Reviewed on 2026-11-10 by Steve's side (own reading, full reruns on Rockfish, an independent Codex review against the
paper). Accepted into the repository as this row's reproduction scripts; agreement with the paper's tables is partial
(binary, normal and covariates agree; several studies 15 of 16 cells; survival about half), see `../runs/`. The only change
made to the pushed code is the cutoff switch in `normal_covariate_optimized.R` described above. Known and kept:

- `normal_optimized.R` and `normal_covariate_optimized.R` keep the source's variance update `nc*var(xc)` (4% above the
  residual sum of squares at nc = 25): with it their rejection rates are within tolerance of the paper's tables;
  `multiple_optimized.R` corrects it.
- The binary logistic version floors g at 0.01; the other scripts replace only an exact 0.
- The Fisher combination in the covariate script drops p-values that are exactly 0, as `metap::sumlog` does.
- The survival script treats every observation as an event (its simulated data are uncensored).
- The claims in the headers about the original code ("formulas retained", "draws matched the original") cannot be
  checked here, because the original code is not in the repository.

Not in the repository yet: a `smoke_test.R` that calls these scripts, and the platform engine. Status and to-dos:
`status.json` in the parent folder (the checklist row A8).
