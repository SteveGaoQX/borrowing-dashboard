# A6 EB-rMAP — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

Start from the MAP prior of A5 (random-effects meta-analysis of the historical controls, approximated by a conjugate
mixture). For each candidate vague weight w on the grid 0, 0.01, …, 1 form the robust MAP (1 − w)·MAP + w·vague,
compute its prior predictive distribution for the current control data, and the two-sided prior-predictive p-value
of the observed data (2·min(P(Y ≤ y), 1 − P(Y ≤ y))). Choose w_EB = the smallest w whose p-value is ≥ γ; if none is,
w_EB = 1. The posterior is the conjugate mixture update of the robust MAP with weight w_EB (Zhang et al. 2023). The
weight is therefore a deterministic, data-dependent function of the observed control result — an empirical-Bayes
choice, not a posterior quantity — so frequentist operating characteristics must come from simulation.

## When to use it

- Same data situation as robust MAP (several historical control studies, summary data, no covariates), when the user
  does not want to prespecify the robust weight and accepts a data-driven one with simulated OCs.
- When near-full borrowing is wanted for "typical" current data and fast withdrawal for atypical data.

## Edge cases and failure modes

- **Weight is a step function of y.** For binary data the weight table over y = 0…n is coarse (0.01 grid); a single
  extra responder can move w by a lot (smoke example: w = 0.02 at y = 8, 0.71 at y = 13, 1 at y = 20 with n = 30).
- **γ is the only tuning parameter and it matters.** Paper values: 0.80 binary, 0.85 normal, 0.75 TTE (MDS-1 adapter
  citing the paper); MDS-1 measured w_EB 0.64 vs 0.56 for γ = 0.80 vs 0.75 on one replicate. High γ makes full
  borrowing rare (smoke example: γ = 0.80 gives w = 0 for only 1 of 31 outcomes).
- **Prior-data conflict.** Handled by construction (large conflict → w → 1, no borrowing); but the double use of the
  current data (to choose w and then in the likelihood) means nominal posterior probabilities are not calibrated —
  type I error must be simulated.
- **Fallback.** If no w reaches γ (extreme y), w = 1 and the reported p-value is NA.
- **Few historical studies.** Inherits A5's τ-prior sensitivity: the MAP's width, hence the predictive p-values,
  depend on the τ prior when H is small.
- **Implementation issues** (EBrmap 1.0): NAMESPACE imports nothing (attach dplyr, tibble); gamma branch passes shape
  and rate where RBesT expects mean and n (correct only for rate = 1); normal branch uses the nearest y grid point.
- **Survival** only under a constant hazard (exponential as Poisson–gamma).

## Endpoints

Binary, continuous (normal, known SD), count (Poisson), time-to-event (exponential, events/exposure) — paper Table 1;
code for all four in EBrmap, with the gamma-branch caveat.

## References

Zhang H, Shen Y, Li J, Ye H, Chiang AY (2023) Adaptively leveraging external data with robust meta-analytical-
predictive prior using empirical Bayes. Pharmaceutical Statistics 22(5):846–860 (arXiv 2109.10237) · Schmidli H et al.
(2014) Biometrics 70:1023–1032 · Neuenschwander B et al. (2010) Clinical Trials 7:5–18 · Box GEP (1980) prior
predictive checks, JRSS A 143:383–430 · Weber S et al. (2021) RBesT, J Stat Softw 100(19).
