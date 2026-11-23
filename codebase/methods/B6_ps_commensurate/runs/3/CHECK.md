# B6 runs/3: degenerate tau

Status (2026-11-23, Sijia): **tau → large passed (continuous, survival; binary at 0.106 MLE-SE, just over the 0.1
line); tau → 0 not usable: the package's commensurate model does not sample small tau reliably.** Numbers from
`../2/run.R` (same fits, `../2/actual.json`) and `divscan.R` (`divscan_binary.json`).

## What is checked

1. **tau → 0** (half-normal scale 1e-3 on the SD tau): the current and external control intercepts are tied, so the
   posterior must equal `fullborrow`, within 2 Monte Carlo SE of the difference.
2. **tau → large** (half-Cauchy scale 1e3): the two intercepts are unlinked. psBayesborrow links only the intercept and
   shares the covariate coefficients across sources, so the limit is **not** `noborrow`; it is the separate-intercept
   model on current + matched external data (`glm` / `lm` / `survreg` with an external-source indicator). Tolerance as
   in runs/2: 0.1 MLE-SE.

## Result, tau → large

| endpoint | posterior mean | separate-intercept MLE | difference / MLE-SE |
|---|---|---|---|
| binary | 0.365 | 0.325 | 0.106 |
| continuous | 0.440 | 0.437 | 0.017 |
| survival | -0.563 | -0.575 | 0.056 |

The binary gap is of the same kind as the fences' (the logistic likelihood is skewed at these sample sizes; the
noborrow posterior already sits 0.037 MLE-SE from its MLE). Divergent transitions: 118–336 of 10,000 draws.

## Result, tau → 0: a sampling problem, not a model property

| endpoint | half-normal(1e-3) mean | fullborrow mean | z (MC SE) | divergent of 10,000 | R-hat | n_eff |
|---|---|---|---|---|---|---|
| binary | 0.669 | 0.643 | 0.49 | 1,668 | 1.105 | 33 |
| continuous | 0.420 | 0.438 | 3.72 | 1,683 | 1.012 | 805 |
| survival | -0.502 | -0.504 | 0.59 | 1,279 | 1.001 | 3,269 |

The binary "pass" only reflects a huge Monte Carlo SE (n_eff 33). Refitting the same binary data with another seed
(`divscan.R`, seed 301) gives 0.859 at scale 1e-3, far from fullborrow's 0.643.

Divergences against the half-normal scale (binary, `divscan_binary.json`, 10,000 draws each):

| scale | 0.001 | 0.01 | 0.1 | 0.5 | 2 |
|---|---|---|---|---|---|
| divergent | 1,165 | 1,707 | 1,228 | 277 | 143 |
| posterior mean | 0.859 | 0.845 | 0.827 | 0.604 | 0.450 |

The model is written in the centred form (`gammaCC ~ normal(gammaEC, tau)`), which gives the usual funnel when tau is
small, and the package does not expose `adapt_delta` or a non-centred version. Consequences for B6:

- Small-tau settings (strong borrowing) cannot be trusted from psBayesborrow; the posterior depends on the seed.
- Even the package-example setting (half-normal 0.5) has about 3% divergent draws (277 of 10,000 here, 30–60 of 1,000
  per fit in the runs/4 pilot), so every production fit must report divergences and R-hat.
- A platform engine for PS_COMMENSURATE should use a non-centred parametrisation (psborrow2 or our own Stan code, as
  the A4 COMMENSURATE engine) rather than psBayesborrow as is.

## Rerun

```
Rscript ../2/run.R 4 5000 ../2      # tau → 0 and tau → large, all endpoints
Rscript divscan.R                    # divergences against the scale (binary), about 3 min
```
