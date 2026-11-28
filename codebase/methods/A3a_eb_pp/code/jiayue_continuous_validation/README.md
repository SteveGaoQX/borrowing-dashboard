# A3a — continuous known-SE empirical-Bayes power-prior check

Original checks completed on 2026-11-19; optimizer defects reproduced and conclusions corrected on 2026-11-28. Submitted for maintainer review on branch `jiayue/A3a-continuous-validation`.

## Requirement and result

Check StudyPrior 0.0.16 `normal.PP.EB` against the single-historical-study, flat-initial-prior, known-variance normal closed form. The existing A3a runs index item 5 specifies an absolute delta-hat tolerance of 1e-4. Only the three original primary comparisons pass; maximum absolute delta-hat difference is 1.25633287312299e-6. Three supplementary scalar marginal-likelihood optimizer checks also pass. For those three original inputs, all native optimizer convergence codes are 0 and no fit warnings occurred. Convergence code 0 does not establish numerical correctness.

| Case | Package delta-hat | Closed-form delta-hat | Absolute difference |
|---|---:|---:|---:|
| Existing A3b cross-check example | 0.7142862024 | 0.7142857143 | 4.8809959e-7 |
| Current and historical means agree | 1 | 1 | 0 |
| Stronger conflict | 0.2941189034 | 0.2941176471 | 1.2563329e-6 |

Historical mean is 0.4, historical SE is sqrt(1/10), and current SE is sqrt(1/50). Current means are 0, 0.4 and 1. These are declared small validation inputs, not patient data or paper-table values. The first is the exact existing A3b smoke example; the other two check the same mathematical rule under agreement and stronger conflict. No repeated-sampling operating-characteristic study is claimed.

## Review correction: continuous status is defect found

Defect found in StudyPrior 0.0.16 normal.PP.EB: only the three original inputs were checked successfully against the closed form. On the 81-point conflict grid (current mean -1.6 to 2.4 by 0.05; historical mean 0.4, historical SE sqrt(0.1), current SE sqrt(0.02)), 27 estimates agree within 1e-4, 46 return NA, and 8 silently return approximately 0.8. Current means 0.9 and 1.5 give reference deltas 0.4347826 and 0.08403361 but return NA (convcode 9999); current mean 2.4 gives reference 0.02512563 but returns 0.7999946 (convcode 0, no warning). Convergence code 0 does not establish numerical correctness.

The native package was rerun locally on 2026-11-28, reproducing all three reviewer examples and the 27/46/8 grid counts. `conflict_grid.csv` records each of the 81 actual native calls in one row, including inputs, reference, result, convergence code, warning and elapsed time. The original six calls remain in `fits.csv`; these are distinct executions, not duplicates. Runtime versions for the grid are in `conflict_environment.json`.

The package uses optimx/L-BFGS-B from delta=0.8 on a raw marginal-density objective. At the allowed lower boundary delta=0 the native expression evaluates 0/0; failed optimization can therefore produce NA with convcode 9999. Under strong conflict the density and its numerical gradient become very small, so the optimizer can remain near its initial value and report convergence. These are package-optimizer defects, not a failure of the closed-form reference. No package code or optimizer settings were modified.

Reproduce the diagnostic grid into a new empty directory:

```sh
Rscript codebase/methods/A3a_eb_pp/code/jiayue_continuous_validation/run_conflict_grid.R /absolute/path/to/new-output
```

This diagnostic runner retains failed estimates rather than stopping at the first failure. The saved-evidence audit verifies both the original passes and the recorded defects; an audit PASS does not mean that the package passed validation.

## Independent reference

Write v_h = historical_SE^2, v_c = current_SE^2 and D = current_mean - historical_mean. With a flat initial prior, the normalized historical power prior is N(historical_mean, v_h/delta). Thus the current mean has predictive distribution N(historical_mean, v_c + v_h/delta). Its density is maximized at predictive variance max(D^2, v_c + v_h), giving

```text
delta_reference = v_h / (max(D^2, v_h + v_c) - v_c).
```

This expression is derived independently from the normal predictive density; it is not copied from the package optimizer. A separate base-R scalar optimization of the log predictive density, including the delta=1 endpoint, is a supplementary check (absolute tolerance 1e-8). The primary package comparison retains the original 1e-4 tolerance.

The native package optimizes using optimx/L-BFGS-B. Its argument names say sd/SD, but for this study-mean likelihood they are the known standard errors of the means. No additional division by sqrt(n) is applied. `normal.PP.EB` returns the discounted historical PRIOR density, not the updated current-data posterior; only its estimated discount is the primary validation target here.

## Execution and reproduction

The full unmodified StudyPrior 0.0.16 package was installed in a task-local library and called through its native namespace. Its normal.PP.EB source is byte-identical to the repository snapshot. No package function, optimizer setting or numerical result was modified. Archived dependencies were installed locally because some are no longer available in the current CRAN package index. Actual versions are in environment.json.

The complete runner was executed twice; the six deterministic comparison rows match exactly. fits.csv records each of the six actual function calls, one row per call, with elapsed time and convergence code. Comparisons are stored once, since the replay is identical. Package-installation attempts do not produce fits and are not represented as model runs.

With StudyPrior 0.0.16 and its dependencies visible to R, reproduce into a new empty output directory:

```sh
Rscript codebase/methods/A3a_eb_pp/code/jiayue_continuous_validation/run.R /absolute/path/to/new-output
```

The runner installs nothing. Use R_LIBS_USER if your installed packages are outside the default library. Saved-evidence audit, without rerunning the model:

```sh
python3 codebase/methods/A3a_eb_pp/code/jiayue_continuous_validation/verify.py
```

## Scope

The original three cases provide only a scoped continuous delta-hat numerical check for one historical study with known SEs and a flat initial prior. It does not validate multiple historical studies, unknown variance, every optimizer regime, or clinical operating characteristics. No platform engine is implemented and no binary/survival task is added.

The reference is independently derived from the normal predictive density and cross-checked against the same closed-form expression attributed to Gravestock & Held (2017) in the research article listed in SOURCE.md. This is a numerical check of the stated formula, not a reproduction of a paper table.

Twelve compact evidence files are included. Existing package sources and documentation are referenced by path/hash rather than recopied. No installed packages, downloads, logs, caches or intermediate versions are included. Text hashes normalize CRLF to LF. Run `python3 verify.py --write-manifest` after intentional evidence changes to regenerate the manifest using that convention. README.md, status.json and the manifest itself are excluded from the hash manifest; status.json is not part of this local evidence submission.
