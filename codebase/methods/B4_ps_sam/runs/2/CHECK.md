# B4 runs/2: the SAM step against the closed form and the official package calls

Status (2026-11-26, Sijia): **passed**, 24 of 24 checks, largest difference 3.6e-15.
Rerun 2026-11-30 on the Mac mini (R 4.5.1), after the engine's prior ESS list moved to current-control patients: **passed**, 25 of 25 checks, largest difference 3.8e-15 (the ESS check now compares on both scales).

## What is checked

Binary (`synthetic_pscl_imbalanced_v1`, informative prior Beta(50.17, 68.94), θ_h = 0.4212, current controls 22 / 50):
for δ = 0.05, 0.1, 0.2 the weight equals the closed-form likelihood-ratio weight w = 1/(1 + R),
R = max(Bin(x | n, θ_h + δ), Bin(x | n, θ_h − δ)) / Bin(x | n, θ_h), and SAMprior::SAM_weight; the mixture equals
SAMprior::SAM_prior; the posterior mean, SD and posterior informative weight equal RBesT::postmix. With prior odds
0.25 the weight equals SAMprior's PPR weight 1/(1 + R/0.25). Continuous (`synthetic_pscl_continuous_imbalanced_v1`):
the PS prior equals SAMprior::PS_prior.norm, the default δ is 0.2 × the current-control SD, the weight equals
SAM_weight and the closed-form normal R, the mixture SAM_prior, the posterior postmix, the ELIR ESS RBesT::ess.

## Result (actual.json)

| case | SAM weight | posterior control mean (SD) |
|---|---|---|
| binary δ = 0.05 | 0.5154 | 0.4293 (0.0448) |
| binary δ = 0.1 | 0.6511 | 0.4283 (0.0423) |
| binary δ = 0.2 | 0.9652 | 0.4269 (0.0383) |
| binary δ = 0.1, prior odds 0.25 | 0.3181 | — |
| continuous, δ = 1.318 (default) | 0.7156 | 21.835 (0.551); ELIR ESS 66.1 current-control patients (81.1 with the PS-weighted external SD) |

Every comparison within 1e-12 (weights) / 1e-10 (priors, posteriors) / 1e-8 (ESS); the largest difference is 3.6e-15.

## Rerun

```
cd codebase/methods/B4_ps_sam/runs/2 && Rscript run.R
```
