# A11 Bayesian discount prior — method metadata

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19). The source paper (Haddad et al. 2017) is paywalled and was not
read; this description follows the bayesDP 1.3.8 source and documentation and the platform engine.

## What it does

A power prior whose exponent is chosen by the data through a fixed, prespecified function. For the control arm:

1. Posterior of the current control parameter under the initial prior alone, and posterior of the historical control
   parameter under the same initial prior (binary: Beta(a0 + x, b0 + n − x) for each).
2. Stochastic comparison: p̂ = 2·min{P(θ_c < θ_h), P(θ_c > θ_h)} — a two-sided tail probability; p̂ near 1 means the two
   posteriors overlap, near 0 means they disagree.
3. Discount function: α = α_max·F(p̂), F = Weibull cdf (shape k, scale λ), the Weibull cdf rescaled to reach 1 at p̂ = 1
   ("scaledweibull"), or the identity.
4. Power prior with weight α on the historical likelihood, then the conjugate update with the current data
   (binary: Beta(a0 + x_c + α·x_h, b0 + n_c − x_c + α·(n_h − x_h))).

`method = "fixed"` computes one α; `method = "mc"` recomputes p̂ and α for every Monte Carlo draw (a different estimator).

## When to use it

- A single (or pooled) historical control cohort, binary / continuous / PWE survival endpoint, and a sponsor that wants a
  transparent, prespecified rule for how fast borrowing is withdrawn (the method comes from the medical-device setting;
  bayesDP's DESCRIPTION says it was developed with the Medical Device Innovation Consortium).
- When a regulator asks for the discount function to be fixed in the protocol and its operating characteristics shown.

## Behaviour under prior-data conflict

- p̂ falls with the distance between the two posteriors, so α falls; with the default Weibull(3, 0.135), α ≈ 1 once
  p̂ ≳ 0.3 and α ≈ 0.1 at p̂ ≈ 0.06 (smoke test). Under a 30% vs 70% conflict the engine test gives α < 1e-6.
- p̂ reacts to **overlap of posteriors**, so a small historical sample with a similar rate borrows fully, and a large
  current sample makes small differences "significant" quickly.

## Edge cases and failure modes

- **The discount function is the whole method.** Shape and scale set how quickly borrowing disappears; they are not
  estimated. Type I error and power must be simulated over the true control rate for the chosen (k, λ); report a
  sensitivity grid over λ (register `support_boundaries`).
- `identity` borrows partially across the whole range of p̂ (α = p̂), Weibull is close to all-or-nothing around λ.
- p̂ is a tail probability, not a probability of exchangeability; it does not tend to 1 under exact agreement in large
  samples (it stays spread on (0, 1)).
- `method = "mc"` gives a random α per draw and noisier results; it is not the estimator the platform validates.
- Package defaults differ from the platform's (`discount_function = "identity"`, `method = "mc"` in bayesDP).
- Several historical studies are pooled into one cohort before the comparison — no between-study heterogeneity.
- `alpha_max < 1` caps borrowing but does not change p̂.

## References

- Haddad T, Himes A, Thompson L, Irony T, Nair R; MDIC Computer Modeling and Simulation Working Group (2017). Incorporation
  of stochastic engineering models as prior information in Bayesian medical device trials. *J Biopharm Stat* 27(6):1089–1103.
- Balcome S, Musgrove D, Haddad T, Hickey GL. bayesDP: Implementation of the Bayesian Discount Prior Approach for Clinical
  Trials, R package 1.3.8 (CRAN).
- Ibrahim JG, Chen MH (2000). Power prior distributions for regression models. *Stat Sci* 15(1):46–60.
