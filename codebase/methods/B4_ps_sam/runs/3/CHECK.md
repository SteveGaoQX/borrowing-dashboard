# B4 runs/3: degenerate weights

Status (2026-11-26, Sijia): **passed**, 11 of 11 checks, largest difference 1.4e-11.

## What is checked

- **w = 1** (binary δ = 1, so θ_h ± δ reach SAMprior's 0.01 / 0.99 clipping and R = 0; continuous δ = 1000 SD): the
  posterior is the PS-weighted informative prior updated by the current controls alone, Beta(a + x, b + n − x)
  (mean, SD and 95 % limits) or the normal-normal update.
- **w = 0** (binary: external controls changed to about 90 % responders against 22 / 50 current; continuous: external
  outcomes shifted by 20 current-control SDs): the posterior equals the vague prior updated by the current controls,
  and the platform's NO_BORROW engine on the same data.

## Result (actual.json)

| case | weight | posterior control mean (SD) | reference |
|---|---|---|---|
| binary w = 1 | 1 − 1e-12 | 0.4267 (0.0379) | Beta(a + x, b + n − x), difference 3.5e-17 |
| binary w = 0 | < 1e-10 | 0.4423 (0.0682) | NO_BORROW, difference 2.5e-13 |
| continuous w = 0 | < 1e-12 | 21.802 (0.932) | NO_BORROW and the vague update, 2.9e-15 |
| continuous w = 1 | 1 | 21.835 (0.551) | PS prior updated by the current controls, 1.5e-14 |

The 95 % limits agree to 1.4e-11 (tolerance 1e-8). The README's planned constant-PS case (covariates independent of the
source) is not in this run: no example dataset has an exactly constant PS.

## Rerun

```
cd codebase/methods/B4_ps_sam/runs/3 && Rscript run.R
```
