# B6 runs/4: operating characteristics against outcome drift

Result: partly passed, 38 of 40 checks. Both commensurate priors lie between the noborrow and fullborrow fences in all
8 scenarios (rejection rate and mean, 32 checks), and with no drift fullborrow is unbiased with a smaller SD than
noborrow (4 checks). Not passed: noborrow's own type I error is 0.042 (scenario 1) and 0.044 (scenario 4), above
0.025 + 0.014 = 0.039.

Two findings for the platform:
- Under adverse drift (external controls with lower response, driftOR 1/1.5) the half-normal(0.5) prior from the
  package examples has type I error 0.060; half-Cauchy(2) has 0.042, close to noborrow.
- 96–100 % of the commensurate fits have divergent transitions: 5.6–7.8 % of draws for half-normal(0.5), 2.2–3.4 % for
  half-Cauchy(2), none for the fences.

Design: binary endpoint, the package's simulator `trial.simulation.bin`. 100 treated + 50 concurrent controls; 1,000
external controls with shifted covariates, 50 chosen by optimal PS matching. External control outcome drifts by
driftOR ∈ {1, 1.5, 2, 1/1.5}. Treated response 0.20 (null) or 0.35 (alternative), control 0.20. Decision P(log-OR > 0)
> 0.975. 500 replicates per scenario, 4 chains × 2000. Run on Cannon (job 63277685).

Type I error (MC SE in brackets):

| driftOR | noborrow | half-Cauchy(2) | half-normal(0.5) | fullborrow |
|---|---|---|---|---|
| 1 | 0.042 (0.009) ✗ | 0.028 (0.007) | 0.022 (0.007) | 0.022 (0.007) |
| 1.5 | 0.038 (0.009) | 0.024 (0.007) | 0.008 (0.004) | 0.006 (0.003) |
| 2 | 0.034 (0.008) | 0.016 (0.006) | 0.012 (0.005) | 0.002 (0.002) |
| 1/1.5 | 0.044 (0.009) ✗ | 0.042 (0.009) | 0.060 (0.011) | 0.090 (0.013) |

Power (true log-OR 0.767):

| driftOR | noborrow | half-Cauchy(2) | half-normal(0.5) | fullborrow |
|---|---|---|---|---|
| 1 | 0.510 | 0.554 | 0.600 | 0.672 |
| 1.5 | 0.534 | 0.512 | 0.456 | 0.422 |
| 2 | 0.508 | 0.440 | 0.356 | 0.252 |
| 1/1.5 | 0.572 | 0.654 | 0.770 | 0.858 |

noborrow above 0.025 is the small-sample logistic model, not the borrowing: with 150 patients the posterior SD of the
log-OR is smaller than its sampling SD (0.46–0.47 against 0.50–0.52) and the estimate is biased away from zero (0.853
against 0.767). Every method fitted to these data has this.

Rerun on Cannon:
```
# copy this folder to /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/B6_ps_commensurate/runs/4, then
bash -l cannon_setup.sh                      # installs psBayesborrow 1.1.0, quick test, submits the 8-task array
module load R/4.5.1-fasrc01 && export R_LIBS_USER=$HOME/apps/R/4.5.1
Rscript summarise.R results actual.json      # every check of expected.json, verdict and pass
```
