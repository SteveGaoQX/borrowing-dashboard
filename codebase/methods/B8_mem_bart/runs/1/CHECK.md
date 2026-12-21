# B8 runs/1: the Bayesian-linear-model MEM against an independent closed form

Result: passed, 18 of 18 checks. Log marginal likelihoods agree to 1.2e-7, MEM probabilities to 8.4e-9, posterior
means within |z| 1.97, posterior variances within 1.9 %.

The package example of `?pate`: `data(adapt)` (three sources, both arms), `y ~ treatment * x + treatment * I(x^2)`,
`estimator = "bayesian_lm"`, 20,000 draws, `exch_prob` (0.5, 0.5), (0.2, 0.8), (0.9, 0.1). The reference in `run.R` is
the normal-inverse-gamma model with the package's prior, with the log marginal likelihood from the normalising
constants (the package uses a multivariate t density). Tolerances: log ML 1e-6, MEM probabilities 1e-7, means |z| ≤ 4,
variances 5 %.

With `exch_prob` 0.5 the MEM probabilities (Supp1 and Supp2 exchangeable / Supp2 only / Supp1 only / neither) are
9.1e-12, 0.0019, 0.9645, 0.0336, and the PATE is 8.388 (SD 0.903).

The inverse-gamma prior on σ² has mean s² (the residual variance) and SD √2 s⁴ (`R/bayes_lm.R`), i.e. b = s² + 1/(2s²),
a = 2 + 1/(2s⁴). So the prior's tightness, and the MEM probabilities, depend on the units of y.

Rerun: `cd codebase/methods/B8_mem_bart/runs/1 && Rscript run.R` (about 20 s)
