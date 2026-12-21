# B5 — Case-weighted power prior (Kwiatkowski et al. 2024)

## Survival code used by the platform

The platform's survival code is [code/freq_ppp_repaired.R](code/freq_ppp_repaired.R). It is Steve's own rewrite of the
method, `fit_adaptive_ph` and its helpers from the RWD_survival project
([read-only copy](../../own_projects/RWD_survival/R/func/ppp_method/freq_ppp.R), project commit 3740870, which already
has the RMST fixes), with two changes marked `B5` in the file:

1. Censoring is counted once per person, on the last row (Zhenyu Tan, PR 16).
2. The fit stops with a message when an interval of the censoring model has no external censoring. Without this stop
   the censoring rate there has no finite estimate, the draws overflow, and `ks::kde` fails.
3. The censoring model has only the intervals that external follow-up reaches. When external follow-up ends before the
   trial's, the later intervals need no censoring rate (Box p-values are computed for external patients only), so they
   are neither fitted nor refused; when it stays in the first interval, one rate is fitted.

The copy in `own_projects/` is left as it was run in the project.

### How this code differs from the authors' supplement code

| | Authors' supplement (`02-full-sims.R`) | Platform (Steve's rewrite) |
|---|---|---|
| External patients who survive the first interval | the remaining time is imputed before the comparison | no imputation; the observed interval is compared |
| Censoring model | events cut at τ, censoring cut separately at κ (median external censoring time); θ > 0 capped | censoring uses the event cut points; no cap |
| Overall discount | `1/(1+exp(-200(2A - 0.99)))`, i.e. q = 400, c = 0.495: almost an on/off switch | q = 20, c = 0.5 (`g_c`) |
| Shrinkage exponent p | 3 | default p_star = 1.5 (Steve's project used 1) |
| Cut points | from the data (medians) | fixed, passed in |
| Parameter draws for the weights | 1 | `nsamp_param = 5` |
| Too few external censorings | runs | stops when fewer than 5 |
| Output | log HR | log HR and RMST |

### An error in the authors' code

The authors fit the censoring model with `1 - nu` on every split row, so a person who is still followed past a cut point
is also counted as censored in the earlier interval. Censoring happens once, at the end of follow-up. In the validation
fixture the external patients have 27 censorings; the authors' rule counts 52. This changes the weights: on one test
data set the mean final weight is 0.40 with the authors' rule and 0.29 with the correct one. Steve's project copies use the authors' rule; the platform does not.

### Checks

[test-cwpp-survival.R](../../../engines/tests/testthat/test-cwpp-survival.R) passes 119 assertions and 93 required
numerical checks (runs/1-4, details in [code/VALIDATION_NOTES.md](code/VALIDATION_NOTES.md)). One of ten separate KDE
accuracy diagnostics misses its 0.03 target (0.943328857421875 against the ideal Box p = 1). The old null-bias studies
were not rerun. Rerun the four saved [validation runs](runs/README.md) from the repository root:

```sh
Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R
```

Requirements: R, testthat, jsonlite, survival, MASS and ks; the runner installs nothing. The saved runs are from the
Mac mini (R 4.5, macOS arm64). Zhenyu's run on Windows gave the same checks but slightly different adaptive results
(run 3, heavy_censoring fixture: log HR -0.4938 there, -0.4925 here; the shift fixture gives -0.66597 on both): floating-point results differ in the last digits between
the two machines, and the patients' Monte Carlo (KDE) Box p-values move with them. Same machine, same seed: identical results.
The decision is a log-HR Wald test; RMST is a point summary. Studio registration and OC calibration are not done.

**Method.** Each external-control patient (more precisely each person-interval row of a piecewise-exponential
model) gets its own power-prior weight a0_i: Box's prior-predictive p-value of that patient's observed time under the
current trial's fitted model, given the patient's covariates. Typical patients get weights near 0.5–1, outliers near 0;
the weights are then shrunk (`rotate3`, exponent p) and switched off altogether when the average weight is too low
(logistic discount `g` at threshold t). The headline analysis plugs the weights into a weighted Poisson GLM for the
piecewise-exponential PH model, so the reported interval is a Wald interval from the weighted likelihood with the
weights treated as fixed; a case-weighted commensurate prior in Stan (`com_a0.stan`) is a variant.

Paper: Kwiatkowski E, Zhu J, Li X, Pang H, Lieberman G, Psioda MA (2024). *Biometrics* 80(2):ujae019,
doi:10.1093/biomtc/ujae019 (PMC10968526; arXiv 2305.05913). Review row B5.

## Studio

`CWPP` (`engines/R/38_engine_cwpp.R`, register entry in `src/dynborrow/register/methods.yaml`) calls
`fit_adaptive_ph()` from `code/freq_ppp_repaired.R` as written, on the participant-level records with every listed
covariate (every external study pooled into one external group):
- reports the log HR of treatment vs control, conditional on the covariates, with the weighted GLM's model-based SE and
  a Wald interval;
- also reports the RMST difference at t* that `fit_adaptive_ph()` returns (standardised over the trial's patients; both
  arms' RMST are in the diagnostics). Neither the paper (no RMST) nor the code gives its SE; the engine's SE is a
  bootstrap (`n_boot`, default 100; `engines/R/39_rmst_bootstrap.R`): the treated, the trial controls and the external
  controls are resampled separately and the whole fit, case weights included, is redone with the same cut points. Each
  resample is a full fit (about 3 s on the 500-patient example), so the default takes about 5 minutes. Decision rules
  on `log_hr` and `rmst_difference` are one-sided Wald z-tests;
- cut points: the code uses one set for the event and the censoring model and stops when an interval has no external
  censoring. The default is one cut at the median external censoring time (the authors' censoring cut). The authors'
  event cut, the median event time, would leave the first interval without external censoring on data with
  administrative censoring (the example `synthetic_pskm_v1`: external censorings at 18-30 months, median event time 6).
  Separate censoring cut points, as the authors have them, are a TODO; the default changes once that is done and checked;
- defaults p_star 1.5, c_star 0.5, q 20, n_param_draws 5 as in the code; the seed is set before the fit;
- `freq_ppp_repaired.R`'s `require()` calls would attach MASS, ks and survival in the engine process; the file is sourced
  into an environment where they do nothing.

`engines/tests/testthat/test-cwpp-engine.R` checks that the engine gives exactly what `fit_adaptive_ph()` gives on the
same records and seed (defaults, and the authors' p 3, c 0.495, q 400 with two cut points) and that the RMST SE is
the SD of `fit_adaptive_ph()` refitted on resamples drawn the same way; `tests/test_cwpp.py` checks
the register, compare-all, the Studio tables and one run through the runner with the result schema.

## Studio, continuous

The paper and the authors' code are survival only. On a continuous endpoint `CWPP` runs the code of the RWD_lang
project (`codebase/own_projects/RWD_lang/R/func/methods/bayes_ppp_func.R` and `weighted_lm.stan`; Steve and Lang
Lang's continuous study), in `engines/R/38_engine_cwpp_continuous.R`:
- `compute_post_param_gibbs()` and `compute_bayes_ppp_w()` are called as written: a Bayesian linear regression of the
  outcome on the covariates, fitted to the trial controls (Gibbs, 400 draws), and each external control's Box p-value
  under it, averaged over the draws, as its case weight. No shrinkage towards 0.5, no overall discount;
- the last step, `compute_bayes_ppp_estimator()`, takes exactly two covariates named `X` and `X_cat` (and dplyr), so the
  engine does that step itself, with the same settings (rstan, one chain, 3,000 warmup, 5,000 iterations, every 10th
  kept: 200 draws). `engines/inst/stan/cwpp_weighted_lm.stan` is `weighted_lm.stan` with a covariate matrix in place of
  its two covariates; priors and the weighted target are unchanged (the whole normal log density times the weight,
  σ included);
- the treatment coefficient is reported as the mean difference with a credible interval and decision probabilities
  from the 200 draws; the seed of the run is passed to all three steps, as the code passes one seed.

Differences from the paper (survival version and its normal example), as the code has them: no shrinkage or discount
(the paper's Web Appendix B shows that such weights raise type I error); the weights multiply σ's part of the log
density too, which pulls σ down because the high weights go to external controls with small residuals (on the example
`synthetic_pscl_continuous_imbalanced_v1`: σ 5.1 in the weighted fit against 6.1 from least squares on the trial, and a
95% interval narrower than full pooling's); the weight model is fitted on the trial controls only (the authors' survival
code fits both trial arms). RWD_lang's own experiment 27 found type I error 0.13–0.25 at nominal 0.05 (result page in the
Rockfish backup, not in this repository).

`engines/tests/testthat/test-cwpp-continuous.R` checks that the engine's case weights equal a direct call of the two
functions, that they agree with the closed-form Box p-value for a normal predictive, 2(1 − Φ(|y − μ|/σ)) averaged over the
draws, to the code's Monte Carlo error, and that `cwpp_weighted_lm.stan` has the same log density as `weighted_lm.stan`
with two covariates (1e-10). No binary version: the paper, the authors' code and the RWD_lang code have none.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot path |
|---|---|---|---|---|---|---|
| 1 | Authors' code published with the paper (`2023-12-31-Code.zip`) | journal supplement (authors' scripts) | 2023-12-31 | https://pmc.ncbi.nlm.nih.gov/articles/PMC10968526/ (supporting information) | survival (PWE PH, covariates age + sex) | `codebase/methods/B5_case_weighted_pp/code/supplement_2023-12-31/` (see code/SOURCE.md) |
| 2 | kwiatkowski-evan/case-weighted-power-priors | GitHub (authors' scripts) | HEAD 7570e7dd, 2022-06-30 | https://github.com/kwiatkowski-evan/case-weighted-power-priors | survival | `codebase/packages/case-weighted-power-priors/` (code/ only; logs, output, rpkgs, slurm excluded) |
| 3 | Steve's RWD_survival `fit_adaptive_ph` | in-house rewrite, the platform's survival code | project commit 3740870 + censoring once per person + no-censoring stop | [code/freq_ppp_repaired.R](code/freq_ppp_repaired.R) | survival | implementation directly assessed in runs/1-4; methodological differences and KDE accuracy flag retained |

The earlier MDS-1 M5_CWPP reimplementation follows the older GitHub settings and
is a separate legacy comparison, not the mathematical oracle for these runs.

No CRAN/GitHub package exists (not in psborrow / psborrow2). URLs checked 2026-10-19 with `curl -sI`: GitHub 200,
PMC 200, arXiv 200, doi.org 302 → publisher (403 to curl, bot block).

## Previously selected reference and legacy smoke test

Candidate 1, the journal supplement: it is what the paper published, and it is newer than the GitHub HEAD (separate
censoring partition, new `rotate3`, `a0 == 0` guard, discount thresholds {0.99, 0}). **Correction to the task brief:**
the headline case-weighted estimator does **not** need Stan — it is `ks::kde` + `glm(family = poisson, weights = a0)`
(02-full-sims.R), as `borrowing_methods_table.md` §2 already notes. Only the two commensurate comparators
(`com_cauchy.stan`, `com_a0.stan`) need cmdstanr + CmdStan, i.e. compilation → Rockfish. The smoke test therefore runs
the headline estimator here and switches the Stan part on automatically where cmdstanr + CmdStan exist.

Packages used (all CRAN binaries or base): survival 3.8.3, MASS 7.3.65, ks 1.15.1 (system library), pracma 2.4.4,
hesim 0.5.8 (installed 2026-10-19 into codebase/.library together with flexsurv, lsoda, mstate, muhaz, rstpm2).
The authors pinned R 4.1.0 and loaded their own builds from `../rpkgs`; versions there are unknown (rpkgs/ was not
snapshotted).

## How to run the smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/B5_case_weighted_pp/smoke_test.R      # ~3 s here; writes smoke_result.json
```

It copies the supplement to a temp directory, sources 01A/01B (the authors' config), sets the scenario index and
`run_com`, and evaluates `02-full-sims.R` from its `for(idx_outer in 1)` loop to the end (skipping only `rm(list = ls())`
and the user-name / `../rpkgs` library block). Two cells of the authors' own design are run: idx_scale 18 (no drift)
and 21 (external hazard × 3), each with 200 treated, 100 concurrent and 100 external patients generated by the
authors' `02A-data-gen.R`. Result on this Mac 2026-10-19: **ok**; Stan comparators not run (no CmdStan).
On Rockfish the same script will also fit `com_cauchy.stan` via `02B-commensurate-prior.R`.

## Endpoint gaps

| endpoint | status |
|---|---|
| survival | covered (PWE PH, 2 intervals, covariates hard-coded as age and sex2 in formulas and in the Stan data block) |
| continuous | in Studio with the RWD_lang project's code (section "Studio, continuous" above); the paper's Web Appendices B/C use a normal endpoint only for the type I error argument (σ known, no covariates), and the paper has no continuous method |
| binary, count | need new derivation: with a discrete predictive, Box's p-value is degenerate and the "uniform weights under compatibility" premise fails (T6-1, T6-2) |

## TODOs

- Run the smoke test on Rockfish (`rockfish/env.sh`) so `com_cauchy.stan` is compiled and fitted (the supplement's
  `com_cauchy.stan` already uses the `array[N]` syntax). `com_a0.stan` (the case-weighted commensurate prior) still uses
  the pre-2.33 syntax (`int trt[N]`) and is commented out in `02B-commensurate-prior.R`; migrate it before use.
- Note for the Stan models: the R driver passes `E = as.numeric(sim.split$external == 0)` (1 = trial row) while the
  Stan comment calls E the "external data source indicator" (platform_todo_evidence.md, row B5); only the sign of the
  drift parameter flips, but document it before reuse.
- The existing callable in-house function accepts covariate names and cut points; its supported PWE variant and
  remaining differences from the published simulation driver are recorded in code/VALIDATION_NOTES.md.
- Vendor the supplement into `codebase/packages/` (vendor_packages.py only handles clones).
