# B3 — PS-stratified Kaplan–Meier / PS-integrated survival tests (PSKM)

Register id: none (no PSKM entry in `src/dynborrow/register/methods.yaml`; `method_id` = null).
Review row B3 of `stat_ai/borrowing_review/borrowing_methods_table.md` (refs [50] Chen et al. 2022 single-arm,
[51] Chen et al. 2024 RCT with time-to-event endpoint). MDS-1 method M7 (`stat_ai/master_dataset/adapters/M7_PSKM.md`).

**Method.** The psrwe PS stage (logistic PS, S strata, trimming, total borrowing A split by PS overlap) followed by
nonparametric survival estimation: within each stratum, a Kaplan–Meier curve in which every retained external control
has weight a_s = A_s / n_ext,s, then strata are averaged with current-trial weights. On top: the survival-probability
difference at a landmark τ, a PS-integrated log-rank statistic, and the RMST difference up to τ. No proportional-hazards
assumption.

## Candidate code

| # | Name | Kind | Version: snapshot / CRAN now / loaded here | URL (curl -sI, 2026-10-19) | Endpoints | Where saved |
|---|---|---|---|---|---|---|
| 1 | psrwe `psrwe_survkm`, `psrwe_survlrk`, `psrwe_survrmst` (+ `psrwe_est`, `psrwe_borrow`, `psrwe_outana`; vignettes `pskm_single`, `pskm_rct`; demos `inst/demo_cjk/ex_4…ex_7`) | cran; authors of [50][51] (FDA CDRH) | 3.2 (commit e22c84c, 2024-07-16) / 3.2-2 (2026-08-21) / **3.2-2** (engines renv) | https://github.com/olssol/psrwe (200) · https://cran.r-project.org/package=psrwe (303 → CRAN page) | survival | `codebase/packages/psrwe` |
| 2 | MDS-1 reference script `run_M7_PSKM.R` (wraps psrwe with pinned settings; writes `reference/answers/M7_PSKM.csv`) | in-house (stat_ai) | built against psrwe 3.2 from the snapshot | `/Users/stevegao/Documents/Codex/stat_ai/master_dataset/reference/run_M7_PSKM.R` | survival | not saved in codebase/ (lives in stat_ai/master_dataset) |

No second public implementation exists (review §2: nonparametric borrowing only in psrwe and srEC/B10). The survival
functions are **identical** in the snapshot (3.2) and the loaded 3.2-2 (every function deparsed and compared,
2026-10-19), and the smoke test reproduces the 3.2-built MDS-1 answer for replicate 1 to 4e-14.

## What we use and why

psrwe (the only implementation; the method authors' code). `survival` 3.8.3 (`survfit`, `survdiff`) is the independent
reference for the no-borrowing degenerate case.

## Smoke test

```
cd borrowing-dashboard && Rscript codebase/methods/B3_pskm/smoke_test.R      # about 13 s
```

1. Borrowing run on simulated data (75 + 75 current, 200 external; exponential event times with covariate effects and a
   treatment hazard ratio exp(−0.4); administrative censoring 18–30 months): 5 strata on the whole current trial,
   A = 50, τ = 12, simple-jackknife SE. S_T(12) − S_C(12) = 0.1245 (SE 0.0678); log-rank and RMST also run.
2. Degenerate check (T3-6): with `nstrata = 1, total_borrow = 0` psrwe equals `survfit` (KM and Greenwood SE, exact),
   `survdiff` (O − E and variance up to τ, 6e-15) and the `survfit` RMST difference (1e-15). Passed.
3. If `stat_ai/master_dataset` is next to the repository: MDS-1 replicate 1 (`null`) with the M7 pinned settings is
   compared with `reference/answers/M7_PSKM.csv` — θ̂, sjk SE, naive SE, overlaps and N_Borrow agree to 4.3e-14.

## Endpoint gaps

Binary / continuous / count: not applicable (survival-only row). Within survival: single external source only
(psrwe pools; MDS-1 pools H1–H4); no covariate adjustment in the outcome model (covariates only in the PS).

## TODOs

- Promote the degenerate check (T3-6) and the MDS-1 replicate check to saved runs; run all 25 MDS-1 replicates × 3
  settings with 3.2-2 against the reference answers (about 8 min) and the 1000-rep M7 OCs on Rockfish.
- Register entry (`PSKM`) and engine adapter, if B3 is to be callable by the agent.
- Document the small RMST-SE difference: in the degenerate case psrwe's RMST-difference SE (0.6454) differs from the
  root-sum-of-squares of `survfit`'s per-arm `se(rmean)` (0.6385) by about 1%; the point estimates agree to 1e-15.
  Cause not investigated.
- Confirm the M7 adapter's note that psrwe 3.2 weights the arm-specific overall curves by arm counts, so
  S_T − S_C from `RCT_Summary` does not equal the reported effect (the effect uses all current patients).
