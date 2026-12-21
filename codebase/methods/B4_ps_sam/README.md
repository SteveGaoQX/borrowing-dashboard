# B4 — PS-integrated self-adapting mixture prior (PS-SAM)

Register id: `PS_SAM` (status `ready` since 2026-10-27, binary and continuous) in `src/dynborrow/register/methods.yaml`;
platform engine `engines/R/24_engine_ps_sam.R`; defaults = the RWD_lang setup, recorded in `HYPERPARAMS.md`; design note
`docs/design/PS_SAM.md`.
Review row B4 of `stat_ai/borrowing_review/borrowing_methods_table.md` (ref [32] Zhao, Yang, Laird, Chen & Yuan 2025;
SAM itself is row A8c, ref [31] Yang et al. 2023).

**Method.** Two steps. (1) A propensity score for "current control vs external control" turns the external controls into
an informative prior that resembles the current population: either by matching (the matched external controls form a
Beta / normal prior) or by ATT odds weights e/(1−e), standardised to Kish's effective sample size n*. (2) That prior is
fed to SAM: a two-component mixture of the informative prior and a vague prior whose weight w is computed from the
current control data by a likelihood-ratio test of prior-data conflict at a clinically significant difference δ —
so borrowing shrinks automatically when the current controls disagree with the PS-adjusted external controls.

## Candidate code

| # | Name | Kind | Version: snapshot / CRAN now / loaded here | URL (curl -sI, 2026-10-19) | Endpoints | Where saved |
|---|---|---|---|---|---|---|
| 1 | SAMprior `PS_prior` (→ `PS_prior.beta`, `PS_prior.norm`) + `SAM_weight` + `SAM_prior` (+ RBesT `postmix`) | cran; authors of [31][32] | 3.0.0 (commit 903e2e3, 2026-04-27) / 3.0.0 (2026-04-27) / **3.0.0** (engines renv) | https://github.com/pengyang0411/SAMprior (200) · https://cran.r-project.org/package=SAMprior (303 → CRAN page) | binary, continuous | `codebase/packages/SAMprior` |
| 2 | Platform PS-SAM engine `engines/R/24_engine_ps_sam.R::engine_ps_sam` (calls #1 as RWD_lang did, plus PS diagnostics; register `PS_SAM` ready, 2026-10-27) | in-house | borrowengines 0.1.0 | `engines/R/24_engine_ps_sam.R` | binary, continuous | `engines/` |
| 3 | Platform SAM engine `engines/R/15_engine_sam.R::engine_sam_samprior` (SAM step only; informative prior from aggregate counts or a MAP prior, no PS step) | in-house | borrowengines 0.1.0 | `engines/R/15_engine_sam.R` | binary, continuous | `engines/` |

The SAMprior Shiny app (https://trialdesign.org, 200) is not code. No other PS-SAM implementation was found by the
review. Snapshot and loaded SAMprior are identical (every function deparsed and compared, 2026-10-19). Supporting
packages loaded here: MatchIt 4.8.1, RBesT 1.12.0 (engines renv).

## What we use and why

SAMprior 3.0.0 — the authors' implementation and the only one with the PS step — through the platform engine (#2), which
takes the PS step as Steve and Lang Lang ran it in RWD_lang (Steve, 2026-10-27, confirmed as his words 2026-12-18); since
PS_SAM 1.2 the binary informative prior carries the paper's initial Beta(1, 1), the continuous vague component is
SAMprior's unit-information prior and continuous delta is required (Steve, 2026-12-18: follow the paper and the authors'
code). Every default with its source is in `HYPERPARAMS.md`. `engines/tests/testthat/test-ps-sam.R` checks it: the
smoke-test numbers below plus the initial Beta(1, 1) come out of the engine,
the PS prior equals an independent glm / trimming / Kish recomputation, the SAM weight the closed-form LRT, continuous
results the direct package calls, and RWD_lang's own block is reproduced on one of its simulated datasets to 1e-10.

## Smoke test

```
cd borrowing-dashboard && Rscript codebase/methods/B4_ps_sam/smoke_test.R      # about 1 s
```

On `examples/datasets/synthetic_pscl_imbalanced_v1` (control rows only: 50 current, 300 external; covariates x1–x4):
`PS_prior` Weighting gives Beta(50.17, 68.94) from 160 external controls kept after trimming (Kish ESS 119.1) and equals an
independent glm / trimming / Kish recomputation exactly; Matching gives Beta(25, 22); the LRT SAM weight with δ = 0.2 is
0.965 and equals the closed form 1/(1 + R); posterior mean control rate 0.4269 (no borrowing 0.4423; truth 0.391).

## Code facts found while testing (SAMprior 3.0.0)

- The informative Beta prior is **Beta(Σw*y, n* − Σw*y)** (Weighting) or **Beta(x_h, n_h − x_h)** (Matching), with no
  initial Beta(1, 1); the roxygen text of `PS_prior` says Beta(a + …, b + …) with a = b = 1. With all external outcomes
  0 or all 1 the code gives a zero shape parameter (Beta(0, n*), checked 2026-12-18). The platform adds the Beta(1, 1)
  since PS_SAM 1.2.
- Weighting trims on the **absolute** PS range `trim = c(0.1, 0.9)`; the PS is P(current | x) estimated on current +
  external controls, so with 50 current vs 300 external controls most PS are small and 140 of 300 external controls were
  trimmed in the smoke test. The trimming bounds need to be set relative to the current/external size ratio.
- Weighting estimates the PS through `MatchIt::matchit(..., method = "nearest")` and discards the matching; Matching
  uses `caliper = 0.2` hard-coded.
- `PS_prior` picks binary vs continuous from the outcome values (all 0/1 → binary); there is no `.gamma` method, so
  survival is not supported (`PS_prior.default` returns the string "Unknown density").

## Endpoint gaps

- **survival:** not in the code or the paper (Zhao 2025 points to Yang 2023's exponential SAM). Task T5-7 (student):
  write `PS_prior.gamma` = PS-weighted (Q_h, r_h) → `mixgamma(..., likelihood = "exp")`, with four modelling choices the
  papers do not settle (how to weight two sufficient statistics, δ on the hazard scale, follow-up-length mismatch,
  explicit vague-component likelihood). About thirty lines of glue.
- **count:** no paper, no code.

## Paper reproduction (runs/4)

Zhao et al. (2025) section 3 rerun with the printed settings (`runs/4/CHECK.md`). For No-borrow, SAM, PS matching,
PS-SAM_M, IPTW and PS-SAM_W, type I error / power (96 of 96 bars with the paper's cutoffs), bias (96 of 96, the paper
plots −bias) and EPSS (81 of 96) agree within Monte Carlo error, and so do the normal-endpoint cutoffs of Table A1 (6 of
6); the binary cutoffs are 0.002-0.011 higher than the paper's (5 of 6 within 3 SE). The MSE bars agree in 48 of 96: the
paper's No-borrow MSE corresponds to 100 treated patients, while its power corresponds to the stated 200. PS-CP is not
reproduced under either reading of its printed prior "log(τ) ~ InverseGamma(0.01, 0.01)". Figure A1 draws scenario S3's
weights in all four panels. With the history held fixed, `calibrate_cutoff_bin_2arm` gives cutoffs 0.936-0.940 for SAM
and PS-SAM_W on the binary design (`runs/4/conditional_cutoff.json`); for PS-SAM_W this holds the propensity-score
prior fixed after one simulated current cohort, so it is not the full procedure's fixed-history type I error.

## Operating characteristics

`examples/oc_demo_ps_sam/FINDINGS.md` (fixed rule, 2026-10-27) and `examples/oc_full/covariate_calib_v1/FINDINGS.md`
(matched type I error against PSCL). With the prior odds opened (PS_SAM 1.1) PS-SAM meets the 5% cap in calibration on
all four histories (fresh data 0.052-0.056). With the default trim and the plan's vague component, continuous PS-SAM
meets it at prior odds 0.003 (delta 0.1 SD: 0.049 and 0.044, fresh 0.053 and 0.0485; power gain over no borrowing
+0.096 and +0.079, 2026-11-28, `low_odds/`); at odds 0.01 it did not (0.0685-0.0785).

## TODOs

- T5-7 survival PS-SAM (exponential), internal acceptance: unit weights reduce to plain SAM; perfect balance equals the
  unweighted fit; w → 0 under extreme conflict and → 1 under full compatibility.
- Done 2026-12-18 (PS_SAM 1.2): the platform adds the paper's initial Beta(1, 1) that `PS_prior.beta` leaves out
  (sections 2.2.1 and 2.2.2), so the all-0 / all-1 case runs. Whether to ask the authors is decided per method, not per
  discrepancy (Steve, 2026-12-18); following the paper settles this one.
- Done 2026-10-27: continuous check (engine tests, instead of a separate smoke run) and the engine adapter (`PS_SAM` ready).
