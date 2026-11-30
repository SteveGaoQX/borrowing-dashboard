# B4 runs/1: the PS step against an independent recomputation and SAMprior's PS_prior

Status (2026-11-26, Sijia): **passed**, 42 of 42 checks, every difference 0 (tolerance 1e-10).

## What is checked

PS-SAM's first step (`engines/R/24_engine_ps_sam.R`, which calls SAMprior's PS_prior.beta / PS_prior.norm with
ps.method "Weighting"): a logistic PS of current-control membership on all covariates (control rows only), external
controls outside the trim range dropped, ATT odds weights e/(1 − e) rescaled to Kish's n*, informative prior
Beta(Σ w y, n* − Σ w y) or N(weighted mean, weighted variance / n*). Reference: `recompute_ps_prior()` in `../common.R`,
base-R glm on a covariate matrix (no MatchIt, no formula), and SAMprior's documented generic `PS_prior`.
4 datasets (balanced, imbalanced, poor overlap: binary; continuous imbalanced) × trim (0.1, 0.9) and (0.01, 0.99).

## Result (actual.json)

| dataset | trim | retained of 300 | Kish n* | informative prior |
|---|---|---|---|---|
| balanced | 0.1–0.9 | 157 | 155.9 | Beta(53.57, 102.33) |
| balanced | 0.01–0.99 | 300 | 243.3 | Beta(90.34, 152.98) |
| imbalanced | 0.1–0.9 | 160 | 119.1 | Beta(50.17, 68.94) |
| imbalanced | 0.01–0.99 | 300 | 168.4 | Beta(71.80, 96.63) |
| poor overlap | 0.1–0.9 | 15 | 7.0 | Beta(2.25, 4.77) |
| poor overlap | 0.01–0.99 | 54 | 9.2 | Beta(3.02, 6.14) |
| continuous imbalanced | 0.1–0.9 | 158 | 114.1 | N(21.853, 0.683²), weighted SD 7.297 |
| continuous imbalanced | 0.01–0.99 | 299 | 166.7 | N(22.069, 0.569²), weighted SD 7.348 |

Engine, recomputation and SAMprior::PS_prior agree exactly in every cell. The same checks are in
`engines/tests/testthat/test-ps-sam.R`.

## Rerun

```
cd codebase/methods/B4_ps_sam/runs/1 && Rscript run.R     # about 10 s; SAMprior, RBesT, MatchIt, jsonlite
```
Run in Claude's cloud workspace: R 4.3.3, SAMprior 3.0.0, RBesT 1.12.0, MatchIt 4.8.1 (the versions in engines/renv.lock).
