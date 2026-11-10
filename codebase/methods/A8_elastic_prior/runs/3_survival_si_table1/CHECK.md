# Run 3: survival_optimized.R against Supporting Information Table 1 of Jiang, Nie & Yuan (2023)

Setting: n_h = 50, n_c = 25, n_t = 50, three intervals (cut points 16 and 28), control hazards (0.01, 0.03, 0.02), delta = exp(1); event times without censoring.

Rerun on Rockfish on 2026-11-10 by Steve's side (review of commit 8764cc1), the script unchanged (the 0.922 comparison below ran a temporary copy with one added line that overwrites the two calibrated cutoffs). Command, from the checkout root:

```
source rockfish/env.sh; R_LIBS=<a library with LaplacesDemon, msm, nph (and R2jags + JAGS for the multiple-history script)> Rscript codebase/methods/A8_elastic_prior/code/survival_optimized.R
```

`expected.csv` holds the paper's cells; the `actual_*.csv` files are the script's result table. Scenario 1 has 10,000 trials, the others 1,000, as in the paper. Tolerance on a rejection rate (runs/README.md): |ours - paper| <= 3 x sqrt(2 p (1 - p) / N) with p the paper's value, i.e. three Monte Carlo standard errors of the difference of two independent runs. The PESS is listed but not judged: the scripts keep only its mean.

## calibrated cutoffs (the script as committed)

Cutoffs: cutoff_EP1 = 0.9708, cutoff_EP2 = 0.9708. R version 4.4.1, 432 s on one core.

| scenario | EP1 paper | EP1 ours | diff | tol | | EP2 paper | EP2 ours | diff | tol | |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5.13 | 4.54 (49.22) | -0.59 | 0.94 | ok | 5.15 | 4.54 (49.42) | -0.61 | 0.94 | ok |
| 2 | 92.7 | 92.60 (49.36) | -0.10 | 3.49 | ok | 92.9 | 92.70 (49.45) | -0.20 | 3.45 | ok |
| 3 | 95.7 | 94.10 (47.82) | -1.60 | 2.72 | ok | 96.2 | 94.50 (48.20) | -1.70 | 2.57 | ok |
| 4 | 86.1 | 85.00 (49.86) | -1.10 | 4.64 | ok | 86.2 | 85.00 (49.90) | -1.20 | 4.63 | ok |
| 5 | 9 | 3.00 (0.15) | -6.00 | 3.84 | **outside** | 9 | 3.00 (0.30) | -6.00 | 3.84 | **outside** |
| 6 | 8.8 | 2.80 (0.00) | -6.00 | 3.80 | **outside** | 8.8 | 2.80 (0.00) | -6.00 | 3.80 | **outside** |
| 7 | 72 | 59.20 (1.85) | -12.80 | 6.02 | **outside** | 72.3 | 59.20 (1.95) | -13.10 | 6.00 | **outside** |
| 8 | 72 | 59.40 (0.14) | -12.60 | 6.02 | **outside** | 72.2 | 59.40 (0.15) | -12.80 | 6.01 | **outside** |

Result: 8 of 16 rejection rates within tolerance, 8 outside; largest difference 13.10 points.

## source cutoff 0.922 (review-only comparison: a temporary copy of the script with the calibrated cutoffs overwritten)

Cutoffs: cutoff_EP1 = 0.922, cutoff_EP2 = 0.922. R version 4.4.1, 430 s on one core.

| scenario | EP1 paper | EP1 ours | diff | tol | | EP2 paper | EP2 ours | diff | tol | |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5.13 | 12.86 (49.22) | +7.73 | 0.94 | **outside** | 5.15 | 12.87 (49.42) | +7.72 | 0.94 | **outside** |
| 2 | 92.7 | 97.30 (49.36) | +4.60 | 3.49 | **outside** | 92.9 | 97.40 (49.45) | +4.50 | 3.45 | **outside** |
| 3 | 95.7 | 96.10 (47.82) | +0.40 | 2.72 | ok | 96.2 | 96.30 (48.20) | +0.10 | 2.57 | ok |
| 4 | 86.1 | 94.60 (49.86) | +8.50 | 4.64 | **outside** | 86.2 | 94.70 (49.90) | +8.50 | 4.63 | **outside** |
| 5 | 9 | 8.40 (0.15) | -0.60 | 3.84 | ok | 9 | 8.40 (0.30) | -0.60 | 3.84 | ok |
| 6 | 8.8 | 8.40 (0.00) | -0.40 | 3.80 | ok | 8.8 | 8.40 (0.00) | -0.40 | 3.80 | ok |
| 7 | 72 | 74.40 (1.85) | +2.40 | 6.02 | ok | 72.3 | 74.40 (1.95) | +2.10 | 6.00 | ok |
| 8 | 72 | 74.70 (0.14) | +2.70 | 6.02 | ok | 72.2 | 74.70 (0.15) | +2.50 | 6.01 | ok |

Result: 10 of 16 rejection rates within tolerance, 6 outside; largest difference 8.50 points.
## Notes

- With the script's calibrated cutoff (0.9708) scenarios 1 to 4 (history congruent with the current control) agree with the paper and scenarios 5 to 8 do not: type I error 3% where the paper has 9%, power 59% where the paper has 72%.
- With the source's cutoff 0.922 it is the other way round: scenarios 5 to 8 are within tolerance of the paper again (8.4% against 9.0% / 8.8%; 74.4% / 74.7% against 72%), so there the cutoff accounts for the difference; but the type I error in scenario 1 is 12.9% where the paper has 5.1%, and the power in scenarios 2 and 4 is too high.
- So neither of the two cutoffs tried matches the whole table. A historical sample different from the authors' (it is generated once per scenario) is a possible explanation, not verified here; the script's header attributes it to msm changing rpexp() in version 1.7 (these runs: msm 1.9).
- The cutoff 0.9708 and the 4.54% in scenario 1 equal the reference numbers in the script's header.
- The simulated event times are not censored.
- Verdict: formulas checked against SI Appendix E; the published numbers are reproduced only in part.
