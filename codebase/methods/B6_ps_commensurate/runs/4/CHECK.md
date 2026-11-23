# B6 runs/4: operating characteristics against outcome drift

Status (2026-11-23, Sijia): **scripts ready and tested in the container (2 to 4 replicates per scenario); production
run (8 scenarios × 500 replicates, 4 chains × 2000) to be submitted on Cannon.**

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
Rscript summarise.R results actual.json      # prints the table and the check; copy actual.json back here
```

## Result

Pending.
