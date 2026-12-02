# B6 runs/3: degenerate tau

Status (Sijia): **tau → large passed for continuous and survival; binary 0.106 MLE-SE (tolerance 0.1, not passed).
tau → 0 not passed: continuous 3.72 MC SE from fullborrow; the fits have 7–31 % divergent draws.** Numbers from
`../2/run.R` (same fits, `../2/actual.json`) and `divscan.R` (`divscan_binary.json`).

actual.json: `pass` false, 4/6 checks passed. Failed: binary tau → large 0.106 MLE-SE (limit 0.1); continuous tau → 0 3.72 MC SE (limit 2).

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

Divergent transitions: 118–336 of 10,000 draws.

## Result, tau → 0

| endpoint | half-normal(1e-3) mean | fullborrow mean | z (MC SE) | divergent of 10,000 | R-hat | n_eff |
|---|---|---|---|---|---|---|
| binary | 0.669 | 0.643 | 0.49 | 1,668 | 1.105 | 33 |
| continuous | 0.420 | 0.438 | 3.72 | 1,683 | 1.012 | 805 |
| survival | -0.502 | -0.504 | 0.59 | 1,279 | 1.001 | 3,269 |

Binary, same data, by half-normal scale (`divscan.R`, two Stan seeds, 10,000 draws each; fullborrow 0.643, noborrow 0.339):

| scale | 0.001 | 0.01 | 0.1 | 0.5 | 2 |
|---|---|---|---|---|---|
| divergent, seed 301 | 1,627 | 686 | 1,762 | 630 | 328 |
| divergent, seed 302 | 1,341 | 3,104 | 1,547 | 539 | 295 |
| posterior mean, seed 301 | 0.633 | 0.649 | 0.626 | 0.523 | 0.449 |
| posterior mean, seed 302 | 0.641 | 0.679 | 0.645 | 0.525 | 0.434 |
| R-hat (worse of the two) | 1.001 | 1.021 | 1.004 | 1.000 | 1.002 |

The package writes the model in the centred form (`gammaCC ~ normal(gammaEC, tau)`) and does not expose `adapt_delta`.

## Rerun

```
Rscript ../2/run.R 4 5000 ../2      # tau → 0 and tau → large, all endpoints
Rscript divscan.R                    # divergences against the scale (binary, two seeds), about 15 min
python3 ../verdict.py 3  # adds rule_checks, n_checks, n_passed, verdict, pass to actual.json
```

The cohort is that of runs/1–2 (`../cohort.R`, `../1/matched_external_ids.json`).
