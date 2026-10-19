# A10 LEAP — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## What it does

The historical data D₀ are modelled by a K-class finite mixture of GLMs, f(y₀ᵢ) = Σ_k γ_k f(y₀ᵢ | β_k, φ_k), and the
current data D by the GLM with parameters (β₁, φ₁) of class 1. Class 1 is the "exchangeable" class; γ₁ (`probs[1]`
in hdbayes) is the probability that a historical subject is exchangeable with the current subjects. The prior on γ is
Dirichlet (Beta for K = 2) and can be truncated to [γ_lower, γ_upper]. Historical subjects classified to other
classes have their own parameters and do not inform β₁. Borrowing is thus adaptive at the subject level rather than
the study level (Alt et al. 2024); the survival version uses PWE models (Alt et al. 2025).

## When to use it

- Patient-level historical data with covariates, where part of the historical population may differ from the
  current population (e.g. different standard of care for a subgroup), and study-level discounting (power prior,
  MAP) would throw away the exchangeable part along with the rest.
- When the posterior of γ (expected fraction of exchangeable historical subjects, a "proportion of data borrowed")
  is a useful summary.

## Edge cases and failure modes

- **Not identifiable for i.i.d. Bernoulli outcomes without covariates.** With intercept-only binary data a mixture of
  Bernoullis is again a Bernoulli: γ and the non-exchangeable class rate enter only through γ p₁ + (1 − γ) p₂, so the
  posterior of γ is driven by its prior. The platform must not offer this configuration (review item 4; register
  `research_extension`). The same weak identification applies, less severely, to covariates with little signal.
- **Label switching** between mixture classes is largely avoided because class 1 is anchored by the current data (our reasoning, not checked in the paper); other
  classes can still switch among themselves for K > 2.
- **Choice of K.** K = 2 (default) is the paper's main setting; larger K adds flexibility and computation.
- **Prior-data conflict.** Handled by moving historical subjects into the non-exchangeable class; with a whole-study
  shift, γ falls towards 0. With weak covariate information, the classification is uncertain and the amount of
  borrowing is prior-sensitive (prob.conc, γ bounds).
- **Treatment effect.** If historical data are controls only, the treatment coefficient in the non-exchangeable class
  is informed only by its prior.
- **Computation.** CmdStan via hdbayes; mixture likelihood over all historical subjects — slower than study-level
  methods; check R-hat and divergences.

## Endpoints

GLM families (binary with covariates, continuous, count; also Gamma and inverse-Gaussian), survival PWE (paper),
AFT and cure-PWE (software only).

## References

Alt EM, Chang X, Jiang X, Liu Q, Mo M, Xia HA, Ibrahim JG (2024) LEAP: the latent exchangeability prior for borrowing
information from historical data. Biometrics 80(3):ujae083 (arXiv 2303.05223) · Alt EM, Chang X, Liu Q, Jiang X, Mo M,
Xia HA, Ibrahim JG (2025) Control arm augmentation and hierarchical modeling in time-to-event trials: advantages and
pitfalls. Biostatistics 26(1):kxaf021 · Alt EM, Chen X, Carvalho LM, Ibrahim JG (2026) hdbayes. R Journal 18(1).
