# B6 runs/1: psBayesborrow against psborrow2, same data and same commensurate model

Status (2026-11-23, Sijia): **passed for both priors (posterior mean and SD of the treatment log-OR within 2 Monte
Carlo SE).** Run in the container (CmdStan 2.36.0 installed there), not on Cannon.

## Why reweighting

Both packages fit the same binary model: logit P(y = 1) = γ_source + θ·treat + β'x with β shared across sources and
γ_current ~ Normal(γ_external, σ), flat (psborrow2: Normal(0, sd 1000)) priors elsewhere. They differ only in where the
borrowing prior sits: psBayesborrow on the SD σ (half-normal or half-Cauchy only), psborrow2 on the precision 1/σ²
(gamma, half-normal, ...). No prior in one family equals one in the other, so the psBayesborrow draws (σ ~
half-Cauchy(1)) are importance-reweighted to the prior that psborrow2 uses, precision ~ Gamma(0.5, b), i.e.
p(σ) ∝ σ⁻² exp(−b/σ²). The weight σ⁻² exp(−b/σ²)(1 + σ²) is bounded, so the reweighted estimates are stable (Kish ESS
23,000–34,000 of 40,000 draws). Two settings: b = 0.125 (σ mode 0.35, strong borrowing) and b = 2 (σ mode 1.41, weak
borrowing).

## Result (actual.json)

| precision prior | psBayesborrow (reweighted): mean (MCSE) / SD (MCSE) | psborrow2: mean (MCSE) / SD (MCSE) | z mean | z SD |
|---|---|---|---|---|
| Gamma(0.5, 0.125) | 0.4947 (0.0023) / 0.4015 (0.0022) | 0.4889 (0.0023) / 0.3992 (0.0020) | 1.75 | 0.77 |
| Gamma(0.5, 2) | 0.3763 (0.0031) / 0.3930 (0.0026) | 0.3807 (0.0022) / 0.3928 (0.0019) | 1.14 | 0.05 |

The stronger-borrowing prior moves θ from 0.38 toward the fullborrow value (0.64, runs/2), as it should, and both
programs agree on that shift. psborrow2: no divergent transitions, R-hat ≤ 1.0002, bulk ESS ≥ 29,000.
psBayesborrow: 432 divergent transitions in 40,000 draws (1.1 %) under the half-Cauchy(1) proposal, the same
centred-parametrisation issue as in runs/3 and runs/4; with this prior it was small enough not to move the answer
beyond 2 MCSE, but the larger z (1.75) is at the strong-borrowing setting, where the funnel matters most.

## Rerun

```
cd codebase/methods/B6_ps_commensurate/runs/1
Rscript run.R .      # about 5 minutes; needs rstan, psBayesborrow 1.1.0, psborrow2 0.0.5.1 and CmdStan
```
