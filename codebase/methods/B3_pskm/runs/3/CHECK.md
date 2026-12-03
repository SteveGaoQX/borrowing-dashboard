# B3 runs/3: Chen et al. (2024) Tables 4–7, 14 rows × 3,000 replicates

Result: partly reproduced, 128 of 129 checks. All 42 means, biases and MSEs, 83 of 84 rejection rates, Table 3's
external survival in S2 and S3 and the fast-jackknife check agree. Not passed: S1N_K5, log-rank test with the jackknife
variance, 0.0537 against 0.038 (limit 0.0148, over by 0.0009).

The six rates of a row come from the same data sets and move together. Ours are higher than the paper in S1N_K5 (by
0.004 to 0.016) and S1N_K1, lower in S1A_K5 and S1A_K1, higher in S3A_K5: no common direction, so the miss looks like
Monte Carlo noise.

Findings:
- Table 2's b0 = −0.280 and bc0 = −0.072 give a 1-year control survival of 0.37 and 63 % censored by 1 year, not
  Table 3's 0.587 and 10 %. We calibrated b0 = −0.949, h = −0.360, bc0 = −2.332 to Table 3 (`truth.R`; h matches Table
  2's −0.359). The external survival of S2 and S3 then comes out 0.493 and 0.537 (paper 0.494, 0.537).
- The paper's "conventional" variance is psrwe's naive one. For the KM test that is survfit's infinitesimal jackknife,
  not Appendix A's weighted Greenwood: with naive all 12 borrowing rows agree, with Appendix A 11 of 12 would fail
  (S1A_K5: naive 0.906, Appendix A 0.848, paper 0.908; both in `summary.csv`).
- psrwe's sjk takes about 7 min per test at this size, so `fastjk.R` computes the same thing in vectorised R; it equals
  psrwe to 1.4e-12 on six full-size data sets (`check_fastjk.R`) and psrwe's estimates to 5.0e-12 in every replicate.

Pass rule (expected.json): a rate agrees when |ours − paper| ≤ 3 √(p (1 − p) (1/3000 + 1/3000)); a mean, bias × 100 or
MSE × 100 when |ours − paper| ≤ 0.0005 + 3 √2 × our Monte Carlo SE.

Files: `replicates.csv.gz` (every replicate), `summary.csv` (one line per table row), `actual.json` (all 129 checks).

Rerun on Cannon (R 4.5.1, psrwe 3.2-2), from this folder: `bash setup_cannon.sh` (truth.R, runs/1, runs/2, then
`run_cannon.slurm`; about 2 h on the test partition), then `python3 summarise.py`.
