# B4 PS-SAM — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). Since 2026-10-27 the platform runs it as register entry `PS_SAM`
(binary and continuous) with the RWD_lang defaults listed in `HYPERPARAMS.md`.

## What it does

Builds the control-arm prior of a current trial from participant-level external controls in two steps:

1. **PS step.** Estimate the propensity score e(x) = P(current control | x) on current + external controls. Either
   *match* external controls to current controls (nearest neighbour, caliper) and use the matched set, or *weight*
   every external control by the ATT odds e/(1 − e) after trimming extreme PS, rescale the weights so they sum to Kish's
   effective sample size n* = (Σw)²/Σw², and form a weighted Beta (binary) or normal (continuous) informative prior.
2. **SAM step.** Mix that informative prior with a vague prior, w × informative + (1 − w) × vague, where w comes from
   the current control data: a likelihood ratio R of "the true control rate is θ_h ± δ" against "it equals θ_h"
   (θ_h = mean of the informative prior, δ = clinically significant difference), w = 1/(1 + R) (or a posterior-
   probability-ratio version with prior odds). The posterior is the conjugate mixture update.

The PS step removes measured covariate differences; the SAM step protects against differences the covariates do not
explain.

## When to use it

- Participant-level covariates for both sources, a binary or continuous endpoint, and concern both about measured
  imbalance and about residual (unmeasured) drift.
- When a dynamic, data-driven amount of borrowing is preferred to the fixed budget of B1 (psrwe) / B2 PSCL.

## Assumptions, edge cases and failure modes

- **Measured confounding only is removed by the PS.** Residual drift is handled only to the extent SAM detects it,
  which depends on δ and on the current control sample size: a drift smaller than δ, or a small current arm, can still
  pass through (SAM's known behaviour; operating characteristics must be simulated — the weight is data-dependent).
- **Overlap and trimming.** Trimming is on the absolute PS scale [0.1, 0.9] by default. Because the PS model is fitted
  on current + external controls, its level depends on the size ratio: with many more external than current controls
  most PS are below 0.1 and a large share of external patients is dropped (140/300 in the smoke test). Choose bounds that
  reflect the ratio, and inspect the PS distribution.
- **Kish ESS** caps the informative prior's size at the effective number of weighted external controls; very uneven
  weights shrink it, which is intended.
- **Matching** keeps at most one external control per current control (ratio 1) within a 0.2 caliper (hard-coded), so the
  matched prior can be much smaller than the external sample (47 of 300 in the smoke test).
- **Initial prior.** The package builds Beta(x*, n* − x*) without a Beta(1, 1) base (documentation says with); with a
  matched set that is all responders or all non-responders this is an improper / degenerate Beta (not tested).
- **Input.** Pass control rows only (current and external), as the package example does; the PS model otherwise
  includes the treatment arm.
- **δ** drives everything in the SAM step: too small and the prior is discarded at the slightest noise; too large and
  real conflict is missed. Calibrate δ and the decision cutoff by simulation (SAMprior's `calibrate_cutoff_*`, `get_OC`).
- **Survival / count** not supported (no gamma method; T5-7 for exponential survival).
- PS-estimation uncertainty is ignored (weights treated as fixed).

## References

- Zhao Y, Yang P, Laird G, Chen J, Yuan Y (2025). PS-SAM: propensity-score-integrated self-adapting mixture prior to dynamically and efficiently borrow information from historical data. J Biopharm Stat 35(6):1067–1082.
- Yang P, Zhao Y, Nie L, Vallejo J, Yuan Y (2023). SAM: self-adapting mixture prior to dynamically borrow information from historical data in clinical trials. Biometrics 79(4):2857–2868.
- Austin PC (2011). An introduction to propensity score methods. Multivariate Behav Res 46:399–424 (ATT weighting, matching).
- Kish L (1965). Survey Sampling (effective sample size).
