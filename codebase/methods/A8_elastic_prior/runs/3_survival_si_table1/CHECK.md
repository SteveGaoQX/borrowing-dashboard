# Run 3: survival_optimized.R against Supporting Information Table 1 of Jiang, Nie & Yuan (2023)

Setting: n_h = 50, n_c = 25, n_t = 50, three intervals (cut points 16 and 28), control hazards (0.01, 0.03, 0.02), delta = exp(1); event times without censoring.

Rerun on Rockfish on 2026-11-10 by Steve's side (review of commit 8764cc1), the script unchanged. Command, from the checkout root:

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

## Notes

- Scenarios 1 to 4 (history congruent with the current control) agree with the paper; scenarios 5 to 8 do not.
- Direct cause: the script recalibrates the efficacy cutoff to 0.9708, the source used 0.922. In scenarios 5 to 8 the elastic prior borrows almost nothing (PESS near 0), so the result is the no-borrowing analysis with a stricter cutoff: type I error 3% where the paper has 9%, power 59% where the paper has 72%.
- Why the cutoff differs: per the script's header, the historical data set is generated once per scenario and msm changed rpexp() in version 1.7, so the same seed gives a different historical sample than the authors had. Not verified here (this run: msm 1.9). The cutoff 0.9708 and the 4.54% in scenario 1 equal the reference numbers in the header.
- The simulated event times are not censored.
- Verdict: method checked against SI Appendix E; published numbers reproduced for the congruent scenarios only.
