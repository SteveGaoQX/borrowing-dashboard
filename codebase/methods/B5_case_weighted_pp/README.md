# B5 — Case-weighted power prior (Kwiatkowski et al. 2024)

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
| 3 | MDS-1 M5_CWPP reference re-implementation | in-house | file in `stat_ai/master_dataset/reference/run_M5_CWPP.R` | — | survival | not copied here (closed-form Box p-value instead of `ks::kde`; follows the GitHub version's t = 0.95, M = 10) |
| 4 | `cwpp()`: candidate 1 as a function | in-house | 2026-12-05 | — | survival | `codebase/methods/B5_case_weighted_pp/code/cwpp.R` |

No CRAN/GitHub package exists (not in psborrow / psborrow2). URLs checked 2026-10-19 with `curl -sI`: GitHub 200,
PMC 200, arXiv 200, doi.org 302 → publisher (403 to curl, bot block).

## Which one we use and why

Candidate 4, `cwpp()` in `code/cwpp.R`: candidate 1 (the journal supplement) written as a function. Candidate 1 is
what the paper published and is newer than the GitHub HEAD (separate censoring partition, new `rotate3`, `a0 == 0`
guard, discount thresholds {0.99, 0}). With `censoring = "authors"`, `cwpp()` gives the supplement's weights and HRs
exactly (runs/1). It differs from the supplement in four ways:

1. Censoring count (a change of definition). The supplement fits the censoring model with `1 - nu` on the split rows,
   so every external patient still at risk at the censoring cut point κ is also counted as censored in interval 1
   (cell 18: 60 censorings instead of 4, a rate 14 times the one after κ). `cwpp()` counts a censoring only on each
   patient's last row (`censoring = "last_row"`, default), the rule Steve set for the platform; RWD_survival keeps the
   authors' rule. In the authors' design this makes the mean raw weight at β3 = 0 0.50 instead of 0.48, and the
   transformed weights lose their power gain: power 0.713 vs 0.840 (no borrowing 0.720), type I error 0.012 vs 0.035
   (runs/3, low censoring).
2. Guard: a censoring interval with no external censoring has no finite log-rate (glm stops at about −22 and the
   draws break the KDE); `cwpp()` then fits one rate for both intervals, and with no external censoring at all uses
   none in the predictive (runs/2).
3. Covariate names and both cut points are arguments (the supplement hard-codes age, sex2 and the two medians).
4. No Stan comparators and no trial-only Cox fit (the supplement's 02-full-sims.R also runs these).

Kept as in the supplement: two intervals only; when κ ≥ τ (τ the event cut point) interval-1 rows draw censoring at the
interval-1 rate throughout; imputed times after τ use one censoring rate (interval 2 if κ > τ, else interval 1);
censoring log-rates above 0 are set to the smaller one; weights of 0 become 1e-6; Box's p-value from `ks::kde`.

**Correction to the task brief:**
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

## Validation runs

`runs/` (details in `runs/README.md`). runs/1: `cwpp()` equals the authors' script draw for draw (24/24). runs/2: the
censoring model, weighted fit, shrinkage and guard agree with closed forms and our own Newton-Raphson; the KDE Box
p-value is off by up to 0.078 when the censoring rate jumps at κ, as the authors' count makes it (46/47). runs/3: the
paper's Section 3 comes out only in part, 119/191 with the authors' count (Figure 2, low censoring, 28/28) and 102/191
with the last-row count.

## Endpoint gaps

| endpoint | status |
|---|---|
| survival | covered (PWE PH, 2 intervals; covariates are an argument of `cwpp()`, the Stan files still hard-code age and sex2) |
| continuous | contested (platform_todo_detail.md §9 item 2): paper's Web Appendices B/C use a normal endpoint only for the type I error argument; unknown-σ² handling and calibration not given |
| binary, count | need new derivation: with a discrete predictive, Box's p-value is degenerate and the "uniform weights under compatibility" premise fails (T6-1, T6-2) |

## TODOs

- Run the smoke test on Rockfish (`rockfish/env.sh`) so `com_cauchy.stan` is compiled and fitted (the supplement's
  `com_cauchy.stan` already uses the `array[N]` syntax). `com_a0.stan` (the case-weighted commensurate prior) still uses
  the pre-2.33 syntax (`int trt[N]`) and is commented out in `02B-commensurate-prior.R`; migrate it before use.
- Note for the Stan models: the R driver passes `E = as.numeric(sim.split$external == 0)` (1 = trial row) while the
  Stan comment calls E the "external data source indicator" (platform_todo_evidence.md, row B5); only the sign of the
  drift parameter flips, but document it before reuse.
- More than two intervals: the predictive in `cwpp()` is, as in the supplement, defined for two only.
- Vendor the supplement into `codebase/packages/` (vendor_packages.py only handles clones).
- Before wrapping `cwpp()` as an engine, add hesim (for `rpwexp`) to `engines/renv.lock`; ks is there already.
- Decide B5-continuous (student vs research) — open question in platform_todo_draft.md.
