# A8c SAM prior — hyperparameter guide (SAMprior 3.0.0)

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## Standalone exponential survival engine (2026-11-29)

[SAM_survival.R](../../own_projects/RWD_survival/R/func/SAM_survival.R) uses an absolute hazard margin
`delta` (default 0.2, inherited from the project prototype), LRT weights and a
`Gamma(D_h,T_h)` informative historical component. These are model choices, not
calibration recommendations. Historical event count and each arm's exposure
must be positive; current-arm event counts may be zero.

- The control vague component remains fixed at Gamma(0.001,0.001).
- Existing `b0_nf=.001,c0_nf=.001` specify the treatment Gamma shape/rate;
  existing `a0_nf=1` and its handling are unchanged.
- The engine retains 10,000 draws and cutoff 0.95. Use `set.seed(...)` before
  calling it; `prob_gt_zero` estimates `P(lambda_t < lambda_c)`.
- A full change of time units would also require rescaling the fixed control
  Gamma rate inside the script. The tests check LRT time-unit invariance and the
  conjugate updater's corresponding Gamma-rate identity separately.

The [mathematical validation](runs/1/CHECK.md) establishes neither error-rate
calibration nor SI Table S4 reproduction. The original five engine arguments are retained.

| hyperparameter | where | meaning | default | how to choose | when to change |
|---|---|---|---|---|---|
| `delta` (δ) | `SAM_weight` | clinically significant difference on the parameter scale (response rate; mean; hazard for gammaMix); defines H1: θ = θ̂_h ± δ | none (required) | elicit clinically, as for a sample-size calculation; the paper uses δ = 0.10 for all binary scenarios (θ_h = 0.2–0.4) and 0.2σ / 0.5σ / 0.8σ for normal; the SAMprior help example uses 0.15 | larger δ → more borrowing and more type I inflation under small drifts; report a sensitivity grid (MDS-1 measured type I 0.067 at δ = 0.10 vs 0.083 at 0.15) |
| `if.prior` (π₁) | `SAM_weight`, `SAM_prior` | informative prior from historical controls, an RBesT mixture (`mixbeta`/`mixnorm`/`mixgamma`) | none | one study or exchangeable studies: conjugate posterior of the pooled data on π₀ (e.g. Beta(a + x_h, b + n_h − x_h)); several heterogeneous studies: MAP (`gMAP` + `automixfit`) | use MAP when between-study heterogeneity is plausible |
| `theta.h` | `SAM_weight` | historical estimate entering the LRT | mean of `if.prior` (`summary(if.prior)['mean']`) | keep the default (paper: θ̂_h = (a + x_h)/(a + b + n_h)) | only to reproduce a published run that fixed it |
| `method.w` | `SAM_weight` | `"LRT"` (fully data-driven) or `"PPR"` (posterior probability ratio) | `"LRT"` | LRT unless prior information on conflict exists | PPR when a prior probability of congruence is elicited |
| `prior.odds` | `SAM_weight` | p(H0)/p(H1) for PPR; ignored under LRT | 1 | elicited | PPR only |
| `nf.prior` (π₀) | `SAM_prior` | vague component | betaMix: Beta(1,1); normMix: unit-information N(mean of if.prior, σ²) with σ = `RBesT::sigma(if.prior)`; gammaMix: Gamma(0.001, 0.001), `likelihood = "exp"` | Beta(1,1) for binary (paper); unit-information N(θ̂_h, σ²) for normal | match the SI's Gamma(0.1, 0.1) when reproducing Table S4; pass a Poisson gamma for counts |
| `weight` | `SAM_prior` | the mixing weight; pass the output of `SAM_weight` | none | always from `SAM_weight` | fixed weights turn SAM into a robust-MAP mixture (comparator only) |
| decision cutoff C | outside the prior (`post_summary_*`, `calibrate_cutoff_*_2arm`) | reject H0 if P(θ_t − θ_c > 0 \| data) > C | — | calibrated by simulation so that type I error is 5% under congruence (paper); 0.975 when no calibration is allowed (MDS-1) | always report how C was chosen |

## Settings used in the smoke test

`if.prior = mixbeta(c(1, 21, 61))` (historical 20/80 pooled on Beta(1,1)); `theta.h = 21/82 = 0.2561`;
`method.w = "LRT"`; `prior.odds = 1`; `delta = 0.15`; current control n = 30, r = 13;
`nf.prior = mixbeta(c(1, 1, 1))`; treatment prior Beta(1,1), 18/30; no random numbers used (seed 20261019 set anyway).
