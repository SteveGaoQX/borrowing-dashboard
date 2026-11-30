# B6 runs/4: operating characteristics against outcome drift

Verdict (actual.json `verdict`, `pass`): **partly passed, 38 of 40 checks.** Not passed: noborrow's type I error
in scenario 1 (driftOR 1) 0.042 and in scenario 4 (driftOR 1/1.5) 0.044, above the limit 0.025 + 0.014 = 0.039 by
0.003 and 0.005 (scenarios 2 and 3, 0.038 and 0.034, pass). Passed: in all 8 scenarios both commensurate priors lie
between the two fences (rejection rate and mean estimate, 32 checks); with driftOR 1 fullborrow is unbiased and has a
smaller empirical SD than noborrow (4 checks). Run on Cannon, job 63277685, 8 scenarios × 500 replicates, 4 chains ×
2000 (4,000 post-warmup draws per fit). Two findings to carry forward: the half-normal(0.5) prior inflates type I error to
0.060 under adverse drift, and 96–100 % of commensurate fits have divergent transitions (2–8 % of their draws).

## Design

Binary endpoint, the package's own simulator `trial.simulation.bin`: current trial 100 treated + 50 concurrent
controls; external pool of 1,000 controls with shifted covariates (cov1 mean 0.3 vs 0, cov2 prevalence 0.5 vs 0.4);
50 external controls chosen by optimal PS matching to the treated arm. The external controls' outcome drifts by an odds
ratio driftOR ∈ {1, 1.5, 2, 1/1.5}. Treated response 0.20 (null, type I error) or 0.35 (alternative, power); control
response 0.20. Methods: noborrow, fullborrow, half-normal(0.5) and half-Cauchy(2.0) on τ. Decision P(log-OR > 0) > 0.975.

## Check (expected.json)

No published table exists for psBayesborrow, so the reference is the two fences on the same replicates: the
commensurate prior's rejection rate and mean estimate must lie between them (2 Monte Carlo SE). Also reported: bias
against the true conditional log-OR, empirical vs posterior SD, and divergent transitions per fit (runs/3 showed the
package's centred parametrisation diverges; the pilot had 15–51 divergent draws per 2,000-draw fit).

## Run on Cannon

```
# copy this folder to /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/B6_ps_commensurate/runs/4, then
bash -l cannon_setup.sh                      # installs psBayesborrow 1.1.0, quick test, submits the 8-task array
# when the 8 tasks finish (about 10 minutes each on 16 cores):
module load R/4.5.1-fasrc01 && export R_LIBS_USER=$HOME/apps/R/4.5.1
Rscript summarise.R results actual.json      # prints the table and every check of expected.json; copy actual.json back here
```

## Result (actual.json; rejection rate with Monte Carlo SE in brackets, 500 replicates per cell)

Type I error (treated response 0.20 = control response):

| driftOR of external controls | noborrow | half-Cauchy(2) | half-normal(0.5) | fullborrow |
|---|---|---|---|---|
| 1 (no drift) | 0.042 (0.009) | 0.028 (0.007) | 0.022 (0.007) | 0.022 (0.007) |
| 1.5 | 0.038 (0.009) | 0.024 (0.007) | 0.008 (0.004) | 0.006 (0.003) |
| 2 | 0.034 (0.008) | 0.016 (0.006) | 0.012 (0.005) | 0.002 (0.002) |
| 1/1.5 | 0.044 (0.009) | 0.042 (0.009) | **0.060 (0.011)** | **0.090 (0.013)** |

Power (treated response 0.35, true log-OR 0.767):

| driftOR | noborrow | half-Cauchy(2) | half-normal(0.5) | fullborrow |
|---|---|---|---|---|
| 1 | 0.510 | 0.554 | 0.600 | 0.672 |
| 1.5 | 0.534 | 0.512 | 0.456 | 0.422 |
| 2 | 0.508 | 0.440 | 0.356 | 0.252 |
| 1/1.5 | 0.572 | 0.654 | 0.770 | 0.858 |

Mean posterior log-OR (null / alternative, no drift): noborrow 0.045 / 0.853, half-Cauchy 0.023 / 0.827, half-normal
0.004 / 0.807, fullborrow -0.009 / 0.790. Under drift 2 (null) the estimates move from 0.084 (noborrow) through -0.024
and -0.170 to -0.373 (fullborrow).

Reading:

- **Between the fences:** 16 of 16 (scenario × prior) cells have both the rejection rate and the mean between the
  fences. The commensurate prior behaves as designed: it gains power when the external controls agree (0.554 / 0.600
  vs 0.510) and moves toward noborrow as the drift grows. The half-Cauchy(2) prior stays closer to noborrow than the
  half-normal(0.5) prior, i.e. it borrows less.
- **Type I error under adverse drift** (external controls with lower response, driftOR 1/1.5): fullborrow 0.090,
  half-normal(0.5) 0.060, half-Cauchy(2) 0.042, noborrow 0.044. The half-normal(0.5) setting of the package examples is
  not robust to this drift; half-Cauchy(2) is.
- **noborrow is itself above 0.025** (0.034–0.044; the four null cells together 0.040, MC SE 0.004); the
  expected.json rule "noborrow about 0.025, within 0.014" fails in scenarios 1 and 4. This is the small-sample logistic model, not the borrowing: with
  150 patients the posterior SD of the log-OR is smaller than its sampling SD (0.46–0.47 vs 0.50–0.52) and the estimate is
  biased away from zero (0.853 vs 0.767). The same holds for every method fitted to these data, so it does not affect
  the between-the-fences check.
- **Divergent transitions in 96–100 % of commensurate fits:** mean per 4,000-draw fit 224–311 for half-normal(0.5)
  (5.6–7.8 %) and 86–135 for half-Cauchy(2) (2.2–3.4 %); none for the fences. This confirms runs/3: the package's
  centred parametrisation is not reliable, and its results should be reported with the divergence count.
