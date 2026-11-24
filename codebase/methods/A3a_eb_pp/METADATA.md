# A3a — Empirical-Bayes power prior: method metadata

**DRAFT — not yet reviewed**

## What it does

Gravestock & Held (2017) keep the power prior π(θ | D0, δ) ∝ L(θ | D0)^δ π0(θ), normalized for each δ, and choose δ by
empirical Bayes: δ̂ = argmax_{δ ∈ [0,1]} L(δ; D0, D), where L(δ; D0, D) = ∫ L(θ | D) π(θ | D0, δ) dθ is the prior
predictive (marginal) likelihood of the current data. For a binary control arm with a Beta(a, b) initial prior this is a
beta-binomial probability, Pr(X = x | N, a + δx0, b + δ(n0 − x0)); for a normal mean with known variance and a flat
initial prior it has a closed form (2017 Appendix A, not re-read here; the expression below is our derivation, which
equals Nikolakopoulos et al. 2018 eq. 9 with z = 1 and matches StudyPrior `normal.PP.EB` to 5e-7 in the A3b smoke test):
δ̂ = (σ²/n0) / ((x̄ − μ0)² − σ²/n1) when (x̄ − μ0)² > σ²/n0 + σ²/n1, else 1. Inference then uses the power-prior posterior at δ̂ (an A1 posterior with a data-chosen a0).

Gravestock & Held (2019) extend this to H historical studies: **Combined** (one δ_h per study, maximized jointly — the
StudyPrior default), **Separate** (single-study EB applied H times — naive, over-borrows when every study individually
resembles the current data), **Pooled** (one common δ), plus fully Bayesian alternatives (δ_h ~ Be(1, 1), or a
Gaussian-copula correlated prior).

## When to use it

- One or a few historical control arms, a binary (or known-variance normal) control endpoint, and the wish for a
  simple, deterministic, data-adaptive discount that is easy to explain (δ̂·n0 "borrowed patients").
- Interim analyses in adaptive designs where the number of borrowed patients is recomputed as data accrue (2017 §3.1).
- As a comparator: Kopp-Schneider et al., Fauvel et al. and Su et al. include an EB power prior (platform_todo_detail.md, "Rows and cells nobody has examined").

## Edge cases and failure modes

- **Type I error is not controlled.** δ̂ is chosen to fit, not to calibrate; with δ̂ = 1 over a wide range of
  near-agreement the type I error approaches that of full borrowing (Nikolakopoulos et al. 2018 show that the ML
  estimator corresponds to z_{1−c/2} = 1 in their PDCCPP family, which for their settings had the same type I error as
  full borrowing). Use A3b (PDCCPP) when type I error control is the design objective.
- **Boundary solutions are common.** δ̂ is often exactly 0 or 1 (2019 Table 1: Combined gives (1, 0, 0)); the
  posterior then ignores the uncertainty in δ. Small current samples make δ̂ jumpy (discreteness of the beta-binomial).
- **Uncertainty in δ is ignored** (plug-in); credible intervals are too narrow relative to A2 (NPP) when δ is weakly
  identified.
- **Multi-study choices differ materially.** Separate over-borrows (each study judged alone); Combined tends to give all
  weight to the nearest study; Pooled forces equal weights. The optimizer in StudyPrior has a single start at δ = 0.005
  (`BB::spg`); for H > 1 check with multiple starts.
- **Box's p-value** is a conflict diagnostic in the 2017 paper, not part of the rule, and is not in the package.
- **Endpoints.** Binary and known-variance normal only (paper and code); no count or survival definition.

## References

- Gravestock I, Held L (2017). Adaptive power priors with empirical Bayes for clinical trials. *Pharm Stat* 16:349–360.
- Gravestock I, Held L (2019). Power priors based on multiple historical studies for binary outcomes. *Biom J* (arXiv 1708.08239).
- Nikolakopoulos S, van der Tweel I, Roes KCB (2018). *Biometrics* 74:874–880.
- Ibrahim JG, Chen MH, Sinha D (2003). On optimality properties of the power prior. *JASA* 98:204–213 (guide value).
- Box GEP (1980). Sampling and Bayes' inference in scientific modelling and robustness. *JRSS A* 143:383–430.

## Survival extension

The in-house Gamma-PWE engine uses a proper independent Gamma prior per interval and discounts historical events and exposure. One discount per study is shared across intervals for Combined; Pooled uses a common discount. It conditions on fitted discounts and assumes independent censoring, common prespecified intervals, and no covariates. Log HR is a proportional-hazards working model.
