# B2 — PS-integrated composite likelihood (PSCL)

Register id `PSCL` (ready, binary and continuous, version 1.1) in `src/dynborrow/register/methods.yaml`. Review row B2
(refs [48] Wang et al. 2020, single arm; [49] Chen et al. 2020, RCT control augmentation).

The PS stage is the same as the psrwe route of B1: logistic PS for trial membership, S strata on the current PS,
external patients outside the current range trimmed, total borrowing A split across strata by PS overlap. Within a
stratum the external likelihood is raised to λ_s = A_s / n_ext,s in a composite likelihood, so a binary control rate is
(n_1 ȳ_1 + A_s ȳ_0) / (n_1 + A_s). Strata are combined with current-trial weights; jackknife SE and a Wald confidence
interval (frequentist, not a credible interval).

## Code

| # | Name | Kind | Version | URL | Endpoints | Saved |
|---|---|---|---|---|---|---|
| 1 | psrwe `psrwe_compl` (+ `psrwe_est`, `psrwe_borrow`, `psrwe_ci`) | cran, authors of [48][49] | 3.2-2 (snapshot 3.2, e22c84c) | https://github.com/olssol/psrwe | binary, continuous | `codebase/packages/psrwe` |
| 2 | Platform adapter `engines/R/16_engine_pscl.R::engine_pscl_psrwe` | in-house | engines/ | — | binary, continuous | `engines/` |
| 3 | Independent oracle `engines/R/17_reference_pscl.R::pscl_reference` (no psrwe code) | in-house | engines/ | — | binary, continuous | `engines/` |

No other implementation of PSCL was found. The composite-likelihood functions are identical in psrwe 3.2 and 3.2-2.
We use the adapter (2): it is the registered route, equals the oracle (3) to 1e-12, and adds the diagnostics a PSCL
result needs (trimming, overlap per stratum, SMD before / after, PS histogram, flags).

## Smoke test

`Rscript codebase/methods/B2_pscl/smoke_test.R` (about 2 s): `run_configuration()` with PSCL on
`synthetic_pscl_imbalanced_v1` at A = 0 and 40, checked against `pscl_reference()`. 2026-10-19: ok, p_control 0.4400 →
0.4195 (SE 0.068 → 0.044), max difference 4.2e-17.

## Validation (runs/README.md)

All seven runs passed: adapter = oracle for binary (runs/1, 1.1e-16) and continuous (runs/5, 7.1e-15); A = 0 and one
stratum equal closed forms (runs/2, 3); OC bias within 3 MC SE where covariates explain the differences (runs/4); the
four other SE methods of psrwe equal independent computations (runs/6); supplementary OC (runs/7): Wald is
anti-conservative with 25 controls or 10 strata, and inverse_distance gives NaN SEs under poor overlap.

## Endpoint gaps

- continuous: covered (engine and oracle since 2026-10-26, runs/5; OC in `examples/oc_full/covariate_calib_v1` and
  runs/7). The dashboard's dataset picker lists binary datasets only.
- count, survival: no paper, no code (B3 PSKM is the survival analogue).

## Open (platform decisions)

Whether to offer cjk (or sjk / sbs) in methods.yaml (runs/6: cjk yes as an option, cbs not as it is), and whether the
engine should guard inverse_distance against strata with overlap 0 (runs/7).
