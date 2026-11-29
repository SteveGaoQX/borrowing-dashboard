# B8 runs/1: the Bayesian-linear-model MEM against an independent closed form

Status (2026-11-29, Sijia): **passed**, 18 of 18 checks.

## What is checked

The package example of `?pate`:
- data: `data(adapt)`, three sources with both arms;
- formula: `y ~ treatment * x + treatment * I(x^2)`;
- estimator: `"bayesian_lm"`, 20,000 draws;
- prior probability of exchangeability (`exch_prob`): (0.5, 0.5), (0.2, 0.8) and (0.9, 0.1).

The reference is written in `run.R` from the normal-inverse-gamma model with the package's prior. It computes the log
marginal likelihood from the normalising constants, a different route from the package's multivariate t density.

Compared for every MEM:
- the log marginal likelihoods (tolerance 1e-6, values about −440);
- the MEM posterior probabilities (1e-7, what 1e-6 on the log likelihoods allows);
- the posterior means of the coefficients and of the PATE (|z| ≤ 4 against the Monte Carlo SE of 20,000 draws);
- the posterior variances of the coefficients (within 5%);
- the PATE mean of the MEM mixture (|z| ≤ 4).

## Result (actual.json)

All 18 checks pass:
- the log marginal likelihoods agree to 1.2e-7;
- the MEM probabilities agree to 8.4e-9;
- the largest |z| is 1.97;
- the posterior variances are within 1.9%.

With `exch_prob` 0.5:
- MEM probabilities (Supp1, Supp2 exchangeable: both / Supp2 only / Supp1 only / neither): 9.1e-12, 0.0019, 0.9645, 0.0336;
- PATE 8.388 (posterior SD 0.903).

**Code fact.** The inverse-gamma prior on σ² has mean s² (the least-squares residual variance) and SD √2 s⁴
(`R/bayes_lm.R`: `ss_sd <- sqrt(2 * ss_mu^4 / 1)`). That is b = s² + 1/(2s²) and a = 2 + 1/(2s⁴), so the prior's
tightness depends on the units of y, and with them the MEM probabilities.

## Rerun

```
cd codebase/methods/B8_mem_bart/runs/1 && Rscript run.R        # about 20 s
```
