# A8c — SAM prior (self-adapting mixture prior)

Yang, Zhao, Nie, Vallejo & Yuan (2023), *Biometrics* 79(4):2857–2868 (review row A8c, was A9; register id `SAM`).
The control-arm prior is a two-component mixture of an informative prior built from the historical controls (pooled
Beta or a MAP prior) and a vague prior. The mixing weight is not prespecified: it is computed from the current control
data by a likelihood-ratio test of H0: θ = θ̂_h against H1: θ = θ̂_h ± δ, where δ is a clinically significant difference,
w = R/(1+R) with R = L(θ̂_h) / max{L(θ̂_h+δ), L(θ̂_h−δ)} (paper eq. 3; SAMprior computes the reciprocal and w = 1/(1+R')).
The posterior is the conjugate mixture update, so everything is closed form.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| 1 | **SAMprior** (`SAM_weight`, `SAM_prior`, `get_OC`, `calibrate_cutoff_*`, `post_summary_*`, `PS_prior`) | cran (GitHub source by the first author) | 3.0.0 (CRAN 2026-04-27; loaded 3.0.0) | https://github.com/pengyang0411/SAMprior · https://cran.r-project.org/package=SAMprior | binary (`betaMix`), continuous (`normMix`), exponential survival (`gammaMix`, `likelihood = "exp"`; no OC functions) | `codebase/packages/SAMprior` (commit 903e2e3, 2026-04-27) |
| 2 | Yang et al. 2023 journal supplement `code/code.R` (calls SAMprior 1.0.0: `SAM_weight`, `SAM_prior`, `get_OC` on the ASAS20 MAP example) | journal supplement | written for SAMprior 1.0.0 (2023-08) | https://doi.org/10.1111/biom.13927 (supplementary material) | binary, continuous (examples only) | not saved in `codebase/packages`; local copy `stat_ai/borrowing_review/papers/31_Yang2023_SAM_code_biom13927.zip` |
| 3 | `engine_sam_samprior` (platform adapter: pooled Beta or MAP informative prior → SAMprior → `RBesT::postmix`) | in-house | borrowengines 0.1.0 | `engines/R/15_engine_sam.R` (this repository) | binary | in-house file in `engines/` |
| 4 | `engine_sam_survival` (platform adapter: exponential model, closed-form Gamma mixture; weight checked against `SAM_weight.gammaMix`) | in-house | borrowengines 0.1.0 | `engines/R/39_engine_sam_survival.R` (this repository) | survival | in-house file in `engines/` |

Also seen, not evaluated: the SAM Shiny app at https://trialdesign.org (web tool, no code); CRAN `BDIB` 0.1.1 (published
2026-10-18) implements a self-adapting mixture prior for *longitudinal* data with informative dropout — a different
model, not reviewed.

**We use SAMprior 3.0.0.** It is the authors' own package, it is on CRAN, it is already in the engines renv library
(RBesT 1.12.0 backend, no compilation), and the platform engine `engines/R/15_engine_sam.R` wraps exactly this call chain.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A8c_sam/smoke_test.R      # ~1 s; writes smoke_result.json
```

Historical controls 20/80, current control 13/30, treatment 18/30, δ = 0.15, informative prior Beta(21, 61) (pooled
history on Beta(1,1)), vague Beta(1,1), LRT weight. Result on this Mac (2026-10-19, R 4.5.1, SAMprior 3.0.0, RBesT 1.12.0):
w = 0.1029 (current rate 0.433 vs historical 0.256 is a conflict), equal to the paper's formula to 1e-10; posterior mean of
p_c = 0.4268, equal to the hand-coded conjugate mixture update to 1e-10; P(p_t > p_c) = 0.906. Status **ok**.

## Versions

Loaded SAMprior 3.0.0 = review table = snapshot = engines renv.lock. RBesT loaded 1.12.0; the review table (2026-09) cites
RBesT 1.11-0. Both binaries were built under R 4.5.2 and load in R 4.5.1 with a warning only. The explainer's remark
"本机装的 2.0.0" refers to an older install (MDS-1 time); it no longer applies to this library.

## Validation evidence (binary only → "partially validated")

- `engines/tests/testthat/test-package-engines.R` ("SAM weight falls under conflict and the engine reproduces
  SAMprior::SAM_weight", tol 1e-10) and `test-reference-runs.R` ("SAM engine posterior equals the conjugate mixture update",
  tol 1e-8). Re-run on this Mac 2026-10-19: all expectations pass.
- MDS-1 M1_SAM reference run with an independent base-R reimplementation that matched all 16 quantities
  (`stat_ai/master_dataset/reference/run_M1_SAM.R`, `answers/M1_SAM.csv`, `tolerances.csv`; README "Notable independent confirmations").
- SAM paper Table 1 Case 1 (binary) reproduced by exact enumeration in base R, all eight cells within 0.0115
  (`stat_ai/workspace 2/RDB_001_…/workspace/outputs/codes/reproduce_sam_table1_case1.R`; `platform_todo_detail.md` RDB_001).

## Endpoint gaps

- **Continuous:** platform adapter since 2026-10-26 (`engine_sam_samprior_normal`, engines/R/22_engines_continuous.R, SAMprior `normMix`), checked in test-continuous.R (weight = `SAM_weight` and the closed-form LRT, also from raw records; prior = `SAM_prior`; posterior = `postmix`); paper Table 2 not reproduced yet.
- **Survival:** exponential (constant hazard) only, via `gammaMix` with `likelihood = "exp"`; `get_OC` returns the string
  "Unknown density" for gammaMix (review table §2). Supporting Information Web Appendix D + Table S4 define the exponential
  case; PWE is one sentence, Weibull/AFT nowhere (tier iii, `platform_todo_detail.md` T6-3). Package vague component is
  Gamma(0.001, 0.001), the SI uses Gamma(0.1, 0.1). Platform adapter since 2026-12-20 (SAM 1.4,
  `engine_sam_survival`, engines/R/39_engine_sam_survival.R): the Web Appendix D model, one constant hazard per arm (the
  dataset's intervals summed), vague component Gamma(0.1, 0.1) as the SI, historical studies added up, delta on the hazard
  scale with no default; closed-form posterior, weight checked against `SAM_weight` (gammaMix) on every run; checked in
  test-sam-survival.R and tests/test_sam_survival.py. No PWE version, no MAP prior on survival, Table S4 not reproduced.
- **Count:** not in the paper; the `gammaMix` route computes the right Poisson LRT only if the user passes a Poisson
  `nf.prior` (default `SAM_prior.gammaMix` hardcodes `likelihood = "exp"`) (review table A8c; T3-4).

## TODOs

1. Save the binary runs under `runs/` (input.json, params.json, expected.json, actual.json, CHECK.md) — see `runs/README.md`.
2. T3-3: reproduce Supporting Information Table S4 (exponential survival) with `SAM_weight.gammaMix`.
3. T3-4: count endpoint through `gammaMix` with a Poisson `nf.prior`; document the default-path failure.
4. Reproduce paper Table 2 (normal endpoint) with the continuous adapter (adapter done 2026-10-26; needs a continuous OC run, e.g. SAMprior `get_OC`).
5. Operating characteristics must be simulated (weight is data-dependent); `get_OC`/`eval_oc_bin_2arm` cover binary/continuous only.
