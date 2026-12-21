# B2 — PS-integrated composite likelihood (PSCL)

Register id: `PSCL` (status `ready`, endpoints binary and continuous, version 1.1) in `src/dynborrow/register/methods.yaml`.
Review row B2 of `stat_ai/borrowing_review/borrowing_methods_table.md` (refs [48] Wang et al. 2020 single-arm,
[49] Chen et al. 2020 RCT control augmentation).

**Method.** Same PS stage as the psrwe route of B1 (logistic PS for trial membership, S strata on the current PS,
trimming of external patients outside the current range, total borrowing A split across strata by PS overlap), but the
inference in each stratum is frequentist: the external likelihood is raised to λ_s = A_s / n_ext,s inside a composite
likelihood, giving for a binary control rate (n_1 ȳ_1 + A_s ȳ_0) / (n_1 + A_s); stratum estimates are combined with
current-trial weights and reported with a jackknife SE and a Wald **confidence** interval (not a credible interval).

## Candidate code

| # | Name | Kind | Version: snapshot / CRAN now / loaded here | URL (curl -sI, 2026-10-19) | Endpoints | Where saved |
|---|---|---|---|---|---|---|
| 1 | psrwe `psrwe_compl` (+ `psrwe_est`, `psrwe_borrow`, `psrwe_ci`, `psrwe_infer`, `psrwe_outana`) | cran; authors of [48][49] (FDA CDRH) | 3.2 (commit e22c84c, 2024-07-16) / 3.2-2 (2026-08-21) / **3.2-2** (engines renv) | https://github.com/olssol/psrwe (200) · https://cran.r-project.org/package=psrwe (303 → CRAN page) | binary, continuous | `codebase/packages/psrwe` |
| 2 | Platform adapter `engines/R/16_engine_pscl.R::engine_pscl_psrwe` (calls psrwe; adds diagnostics) | in-house | borrowengines (engines/), 2026-10-17 | `engines/R/16_engine_pscl.R` | binary, continuous (since 2026-10-26) | `engines/` |
| 3 | Independent base-R oracle `engines/R/17_reference_pscl.R::pscl_reference` (no psrwe code) | in-house | 2026-10-17 | `engines/R/17_reference_pscl.R` | binary, continuous (since 2026-10-26) | `engines/` |

No other public implementation of PSCL was found by the review (§2 package matrix lists only psrwe). The composite
likelihood functions (`psrwe_compl`, `rwe_cl`) are **identical** in the snapshot (3.2) and the loaded 3.2-2 (every
function deparsed and compared, 2026-10-19); `psrwe_compl_watt` exists only in the GitHub snapshot.

## What we use and why

The platform's adapter (#2) over psrwe (#1): it is the registered, validated route — estimates, SEs, Wald limits and
per-stratum A_s / λ_s equal the independent oracle (#3) to 1e-12 on 3 synthetic scenarios × 2 allocations ×
A ∈ {0, 40, 150} (`engines/tests/testthat/test-pscl.R`; saved as runs/1 and, for continuous, runs/5), and it adds the diagnostics a PSCL result needs (trimming, PS
overlap per stratum, SMD before/after/within strata, PS histogram, flags).

## Smoke test

```
cd borrowing-dashboard && Rscript codebase/methods/B2_pscl/smoke_test.R      # about 2 s
```

Sources `engines/R/*.R` (as `engines/tests/testthat/helper-load.R` does, no package install), runs
`run_configuration()` with method `PSCL` on `examples/datasets/synthetic_pscl_imbalanced_v1` (100 + 50 current, 300
external, 4 covariates) at A = 0 and A = 40 (5 strata, distance allocation, jackknife), and checks every estimate, SE,
interval limit and λ_s against `pscl_reference()` with psrwe's overlaps plugged in. Result 2026-10-19: ok; p_control
0.4400 → 0.4195 (SE 0.068 → 0.044), RD 0.1197, max |difference| 4.2e-17. In addition the full engines test file
`test-pscl.R` was run once on this Mac today: 418 expectations, 0 failures, 4 s.

## Validated runs

`runs/1`–`runs/7` (2026-11-26/27, Sijia; overview in runs/README.md, each with input, params, seed, expected, actual and
CHECK.md): adapter vs the independent oracle, binary (runs/1, 1.1e-16) and continuous (runs/5, 7.1e-15); A = 0 and one
stratum against closed forms (runs/2, 3, exact); the OC study against the known truth (runs/4); psrwe's other SE
methods sjk, cjk, sbs, cbs against independent computations (runs/6, 5.1e-15); a supplementary OC study over sample
size, number of strata, inverse_distance, PS-model misspecification and continuous poor overlap (runs/7).

## Endpoint gaps

- **continuous:** in the platform engine and in the oracle `pscl_reference(outcome_type = "continuous")` since
  2026-10-26; equal to 1e-12 on `synthetic_pscl_continuous_imbalanced_v1` (test-continuous.R, runs/5). OC: fixed-history
  calibration in `examples/oc_full/covariate_calib_v1`, poor overlap and imbalance in runs/7. The dashboard's dataset
  picker lists binary datasets only (platform, not this row).
- **count, survival:** no paper, no code (the survival analogue is B3 PSKM, a different estimator).

## TODOs

None for this row. Platform decisions, not made here: whether to expose cjk (or sjk / sbs) in methods.yaml (runs/6 recommends cjk as an
option and cbs not as it is). `inverse_distance` is no longer offered (the engine accepts only `distance`).

**PSCL 1.2 (2026-12-18).** Strata and trimming are now on the PS of all current participants, and only `distance`
allocation is offered. Every run in `runs/` (1–8) and the OC studies were made before 1.2 (PSCL 1.0 or 1.1, strata on current
controls only). To reproduce them, check out commit 55b753b; on the current code runs 1, 5 and 6 stop or compare different cuts.
