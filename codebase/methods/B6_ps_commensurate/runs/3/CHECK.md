# B6 runs/3: degenerate τ

Result: partly passed, 4 of 6 checks. τ → large: continuous and survival pass, binary is 0.106 MLE-SE from the
reference (limit 0.1). τ → 0: binary and survival pass, continuous is 3.72 MC SE from fullborrow (limit 2). The τ → 0
fits have 13–17 % divergent draws, so psBayesborrow cannot be trusted for strong borrowing.

References:
- τ → 0 (half-normal scale 1e-3): the two control intercepts are tied, so the result should equal fullborrow.
- τ → large (half-Cauchy scale 1e3): the intercepts are unlinked. psBayesborrow shares the covariate coefficients
  across sources, so the limit is the separate-intercept MLE on current + matched external data, not noborrow.

| endpoint | τ → large: mean | separate-intercept MLE | / MLE-SE | τ → 0: mean | fullborrow | z (MC SE) | divergent / 10,000 | R-hat | n_eff |
|---|---|---|---|---|---|---|---|---|---|
| binary | 0.365 | 0.325 | 0.106 ✗ | 0.669 | 0.643 | 0.49 | 1,668 | 1.105 | 33 |
| continuous | 0.440 | 0.437 | 0.017 | 0.420 | 0.438 | 3.72 ✗ | 1,683 | 1.012 | 805 |
| survival | −0.563 | −0.575 | 0.056 | −0.502 | −0.504 | 0.59 | 1,279 | 1.001 | 3,269 |

Divergences against the half-normal scale, binary, two Stan seeds (`divscan.R`; fullborrow 0.643, noborrow 0.339):

| scale | 0.001 | 0.01 | 0.1 | 0.5 | 2 |
|---|---|---|---|---|---|
| divergent, seed 301 | 1,627 | 686 | 1,762 | 630 | 328 |
| divergent, seed 302 | 1,341 | 3,104 | 1,547 | 539 | 295 |
| mean, seed 301 | 0.633 | 0.649 | 0.626 | 0.523 | 0.449 |
| mean, seed 302 | 0.641 | 0.679 | 0.645 | 0.525 | 0.434 |

The package writes the model in the centred form (`gammaCC ~ normal(gammaEC, tau)`) and does not expose `adapt_delta`.

Rerun:
```
Rscript ../2/run.R 4 5000 ../2      # the τ → 0 and τ → large fits
Rscript divscan.R                    # about 15 minutes
python3 ../verdict.py 3              # writes actual.json
```
