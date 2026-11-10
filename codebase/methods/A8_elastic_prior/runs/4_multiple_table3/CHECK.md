# Run 4: multiple_optimized.R against main text Table 3 of Jiang, Nie & Yuan (2023)

Setting: four historical studies, n_c = 25, n_t = 50, sigma = 1; MAP prior fitted once with JAGS and shifted per scenario.

Rerun on Rockfish on 2026-11-10 by Steve's side (review of commit 8764cc1), the script unchanged. Command, from the checkout root:

```
source rockfish/env.sh; R_LIBS=<a library with LaplacesDemon, msm, nph (and R2jags + JAGS for the multiple-history script)> Rscript codebase/methods/A8_elastic_prior/code/multiple_optimized.R
```

`expected.csv` holds the paper's cells; the `actual_*.csv` files are the script's result table. Scenario 1 has 10,000 trials, the others 1,000, as in the paper. Tolerance on a rejection rate (runs/README.md): |ours - paper| <= 3 x sqrt(2 p (1 - p) / N) with p the paper's value, i.e. three Monte Carlo standard errors of the difference of two independent runs. The PESS is listed but not judged: the scripts keep only its mean.

## corrected variance update and calibrated cutoffs (the script as committed)

Cutoffs: cutoff_EMAP1 = 0.91801, cutoff_EMAP2 = 0.92331. R version 4.4.1, 220 s on one core.

| scenario | EMAP1 paper | EMAP1 ours | diff | tol | | EMAP2 paper | EMAP2 ours | diff | tol | |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 5.18 (29.3) | 4.34 (30.44) | -0.84 | 0.94 | ok | 5.37 (29.1) | 4.40 (30.19) | -0.97 | 0.96 | **outside** |
| 2 | 91 (29.3) | 89.20 (30.49) | -1.80 | 3.84 | ok | 90.7 (29.1) | 88.10 (30.16) | -2.60 | 3.90 | ok |
| 3 | 94.2 (29.1) | 94.00 (30.36) | -0.20 | 3.14 | ok | 93.3 (28.9) | 92.80 (29.94) | -0.50 | 3.35 | ok |
| 4 | 84.6 (28.9) | 82.30 (30.11) | -2.30 | 4.84 | ok | 84.3 (28.6) | 81.50 (29.67) | -2.80 | 4.88 | ok |
| 5 | 8.5 (0.7) | 8.00 (0.86) | -0.50 | 3.74 | ok | 7.8 (0.4) | 6.70 (0.46) | -1.10 | 3.60 | ok |
| 6 | 7.7 (0) | 7.10 (0.03) | -0.60 | 3.58 | ok | 7.6 (0) | 6.40 (0.00) | -1.20 | 3.56 | ok |
| 7 | 61.3 (11.5) | 56.90 (13.23) | -4.40 | 6.53 | ok | 67.1 (8.4) | 64.40 (8.61) | -2.70 | 6.30 | ok |
| 8 | 75.3 (0) | 73.00 (0.60) | -2.30 | 5.79 | ok | 75.1 (0.2) | 70.60 (0.15) | -4.50 | 5.80 | ok |

Result: 15 of 16 rejection rates within tolerance, 1 outside; largest difference 4.50 points.
## Notes

- The script differs from its source in two ways that move the numbers: the variance update is (nc-1)*var(xc) instead of nc*var(xc) (correct_variance <- FALSE restores the source), and the cutoffs are recalibrated (0.9180 / 0.9233). The type I error is then 4.34% / 4.40% on independent seeds, below the paper's 5.18% / 5.37%, and the power is lower by 0.2 to 4.5 points.
- The MAP prior is fitted once with JAGS on the baseline historical studies and shifted for the other scenarios; MAP mean 1.018, sd 0.181, PESS 30.5 (log lines kept in session.txt; the source hard-coded 29.41).
- The 4.34% / 4.40% equal the reference numbers in the script's header.
- Verdict: close to the paper, with a known systematic difference; the source-formula run that the header reports (5.10% / 5.28%, 91.1% / 90.7%) was not repeated here.
