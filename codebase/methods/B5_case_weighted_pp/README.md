# B5 — Case-weighted power prior (Kwiatkowski et al. 2024)

## Existing survival implementation: mathematical checks (2026-11-29)

The implementation now being assessed is the existing callable
[freq_ppp.R](../../own_projects/RWD_survival/R/func/ppp_method/freq_ppp.R).
No replacement engine was written. [Validation notes](code/VALIDATION_NOTES.md)
describe the 17-added/23-removed-line source patch, independent references and
remaining limitations. Three local repairs correct terminal censoring counts,
RMST interval/time-origin mapping, and numerical integration at small hazards.

[test-cwpp-survival.R](../../../engines/tests/testthat/test-cwpp-survival.R)
passes 107 assertions and 91 required numerical checks. Ten additional finite-KDE
accuracy diagnostics are reported separately; one misses the declared 0.03 target
(0.943328857421875 versus ideal Box p=1). Overall status is **partially validated**.
The old null-bias studies were not rerun, so those flags remain open.

Re-run the four saved [validation runs](runs/README.md) from the repository root:

```sh
Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R
```

Requirements: R, testthat, jsonlite, survival, MASS and ks. The runner also checks
the ignored `codebase/.library`; it installs nothing. The recorded Windows run uses
R 4.5.2 and ks 1.15.3. CmdStan and hesim are not needed for these checks.
The authors' supplement below is retained unchanged as a reference and legacy
smoke-test target. The in-house implementation has different imputation,
censoring-partition and calibration choices; full-pipeline equivalence is not claimed.
Its decision remains a log-HR Wald test; RMST outputs are point summaries.
Dashboard registration, paper reproduction and OC calibration remain pending.

**Method.** Each external-control patient (more precisely each person-interval row of a piecewise-exponential
model) gets its own power-prior weight a0_i: Box's prior-predictive p-value of that patient's observed time under the
current trial's fitted model, given the patient's covariates. Typical patients get weights near 0.5–1, outliers near 0;
the weights are then shrunk (`rotate3`, exponent p) and switched off altogether when the average weight is too low
(logistic discount `g` at threshold t). The headline analysis plugs the weights into a weighted Poisson GLM for the
piecewise-exponential PH model, so the reported interval is a Wald interval from the weighted likelihood with the
weights treated as fixed; a case-weighted commensurate prior in Stan (`com_a0.stan`) is a variant.

Paper: Kwiatkowski E, Zhu J, Li X, Pang H, Lieberman G, Psioda MA (2024). *Biometrics* 80(2):ujae019,
doi:10.1093/biomtc/ujae019 (PMC10968526; arXiv 2305.05913). Review row B5.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot path |
|---|---|---|---|---|---|---|
| 1 | Authors' code published with the paper (`2023-12-31-Code.zip`) | journal supplement (authors' scripts) | 2023-12-31 | https://pmc.ncbi.nlm.nih.gov/articles/PMC10968526/ (supporting information) | survival (PWE PH, covariates age + sex) | `codebase/methods/B5_case_weighted_pp/code/supplement_2023-12-31/` (see code/SOURCE.md) |
| 2 | kwiatkowski-evan/case-weighted-power-priors | GitHub (authors' scripts) | HEAD 7570e7dd, 2022-06-30 | https://github.com/kwiatkowski-evan/case-weighted-power-priors | survival | `codebase/packages/case-weighted-power-priors/` (code/ only; logs, output, rpkgs, slurm excluded) |
| 3 | Existing RWD_survival `fit_adaptive_ph` | in-house callable variant | baseline `edf404e` with mathematical repairs | [source](../../own_projects/RWD_survival/R/func/ppp_method/freq_ppp.R) | survival | implementation directly assessed in runs/1-4; methodological differences and KDE accuracy flag retained |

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
| continuous | contested (platform_todo_detail.md §9 item 2): paper's Web Appendices B/C use a normal endpoint only for the type I error argument; unknown-σ² handling and calibration not given |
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
- Decide B5-continuous (student vs research) — open question in platform_todo_draft.md.
