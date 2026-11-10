# Run 5: normal_covariate_optimized.R against Supporting Information Table 2 of Jiang, Nie & Yuan (2023)

Setting: n_h = 50, n_c = 25, n_t = 50, outcome sd 1.1, one binary and one continuous covariate; delta = 1, 0.2, 1.5.

Rerun on Rockfish on 2026-11-10 by Steve's side (review of commit 8764cc1), the script unchanged apart from the cutoff switch added in the review (see code/SOURCE.md). Command, from the checkout root:

```
source rockfish/env.sh; R_LIBS=<a library with LaplacesDemon, msm, nph (and R2jags + JAGS for the multiple-history script)> Rscript codebase/methods/A8_elastic_prior/code/normal_covariate_optimized.R    # A8_USE_CALIBRATED_CUTOFF=0 for the source cutoff
```

`expected.csv` holds the paper's cells; the `actual_*.csv` files are the script's result table. Scenario 1 has 10,000 trials, the others 1,000, as in the paper. Tolerance on a rejection rate (runs/README.md): |ours - paper| <= 3 x sqrt(2 p (1 - p) / N) with p the paper's value, i.e. three Monte Carlo standard errors of the difference of two independent runs. The PESS is listed but not judged: the scripts keep only its mean.

## source cutoff 0.912 (A8_USE_CALIBRATED_CUTOFF=0)

Cutoffs: evaluation cutoff (source, both methods) = 0.912. R version 4.4.1, 327 s on one core.

| scenario | EPC1 paper | EPC1 ours | diff | tol | | EPC2 paper | EPC2 ours | diff | tol | |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5.05 (50) | 5.06 (49.97) | +0.01 | 0.93 | ok | 5.02 (50) | 5.06 (49.94) | +0.04 | 0.93 | ok |
| 2 | 90.3 (50) | 90.30 (50.00) | +0.00 | 3.97 | ok | 90.3 (50) | 90.30 (49.95) | +0.00 | 3.97 | ok |
| 3 | 94.5 (50) | 94.60 (50.00) | +0.10 | 3.06 | ok | 94.5 (50) | 94.60 (49.95) | +0.10 | 3.06 | ok |
| 4 | 81.4 (50) | 81.30 (50.00) | -0.10 | 5.22 | ok | 81.5 (50) | 81.30 (49.95) | -0.20 | 5.21 | ok |
| 5 | 7.4 (0) | 7.30 (0.00) | -0.10 | 3.51 | ok | 7.3 (0) | 7.40 (0.00) | +0.10 | 3.49 | ok |
| 6 | 7.3 (0) | 7.30 (0.00) | +0.00 | 3.49 | ok | 7.3 (0) | 7.40 (0.00) | +0.10 | 3.49 | ok |
| 7 | 67.8 (0) | 68.00 (0.03) | +0.20 | 6.27 | ok | 67.8 (0) | 67.90 (0.00) | +0.10 | 6.27 | ok |
| 8 | 67.8 (0) | 68.00 (0.00) | +0.20 | 6.27 | ok | 67.8 (0) | 67.90 (0.00) | +0.10 | 6.27 | ok |

Result: all 16 rejection rates within tolerance; largest difference 0.20 points.

## calibrated cutoffs (default)

Cutoffs: cutoff_EPC1 = 0.9189, cutoff_EPC2 = 0.918905. R version 4.4.1, 325 s on one core.

| scenario | EPC1 paper | EPC1 ours | diff | tol | | EPC2 paper | EPC2 ours | diff | tol | |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5.05 (50) | 4.48 (49.97) | -0.57 | 0.93 | ok | 5.02 (50) | 4.48 (49.94) | -0.54 | 0.93 | ok |
| 2 | 90.3 (50) | 88.80 (50.00) | -1.50 | 3.97 | ok | 90.3 (50) | 88.80 (49.95) | -1.50 | 3.97 | ok |
| 3 | 94.5 (50) | 94.50 (50.00) | +0.00 | 3.06 | ok | 94.5 (50) | 94.50 (49.95) | +0.00 | 3.06 | ok |
| 4 | 81.4 (50) | 80.30 (50.00) | -1.10 | 5.22 | ok | 81.5 (50) | 80.30 (49.95) | -1.20 | 5.21 | ok |
| 5 | 7.4 (0) | 7.00 (0.00) | -0.40 | 3.51 | ok | 7.3 (0) | 6.90 (0.00) | -0.40 | 3.49 | ok |
| 6 | 7.3 (0) | 7.00 (0.00) | -0.30 | 3.49 | ok | 7.3 (0) | 6.90 (0.00) | -0.40 | 3.49 | ok |
| 7 | 67.8 (0) | 66.90 (0.03) | -0.90 | 6.27 | ok | 67.8 (0) | 66.30 (0.00) | -1.50 | 6.27 | ok |
| 8 | 67.8 (0) | 66.90 (0.00) | -0.90 | 6.27 | ok | 67.8 (0) | 66.30 (0.00) | -1.50 | 6.27 | ok |

Result: all 16 rejection rates within tolerance; largest difference 1.50 points.
## Notes

- As pushed, the script computed the calibrated cutoffs but evaluated with the literal 0.912; the review added the switch use_calibrated_cutoff (code/SOURCE.md). Both settings are above.
- With the source cutoff every rejection rate is within 0.2 points of the paper. With the calibrated cutoffs (0.9189) the type I error on independent seeds is 4.48%, as the script's header says, and the other cells are lower accordingly.
- The script keeps the source's variance update nc*var(xc) and the outcome sd 1.1 (Appendix J writes N(mean, 1.1)).
- Verdict: all 16 rejection rates within tolerance with either cutoff; closest to the paper with the source cutoff.
