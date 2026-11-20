# A3a — continuous known-SE empirical-Bayes power-prior check

Completed locally on 2026-11-19; submitted for maintainer review on branch `jiayue/A3a-continuous-validation`.

## Requirement and result

Check StudyPrior 0.0.16 `normal.PP.EB` against the single-historical-study, flat-initial-prior, known-variance normal closed form. The existing A3a runs index item 5 specifies an absolute delta-hat tolerance of 1e-4. All three primary comparisons pass; maximum absolute delta-hat difference is 1.25633287312299e-6. Three supplementary scalar marginal-likelihood optimizer checks also pass. All native optimizer convergence codes are 0; no fit warnings occurred.

| Case | Package delta-hat | Closed-form delta-hat | Absolute difference |
|---|---:|---:|---:|
| Existing A3b cross-check example | 0.7142862024 | 0.7142857143 | 4.8809959e-7 |
| Current and historical means agree | 1 | 1 | 0 |
| Stronger conflict | 0.2941189034 | 0.2941176471 | 1.2563329e-6 |

Historical mean is 0.4, historical SE is sqrt(1/10), and current SE is sqrt(1/50). Current means are 0, 0.4 and 1. These are declared small validation inputs, not patient data or paper-table values. The first is the exact existing A3b smoke example; the other two check the same mathematical rule under agreement and stronger conflict. No repeated-sampling operating-characteristic study is claimed.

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

This completes a scoped continuous delta-hat numerical check for one historical study with known SEs and a flat initial prior. It does not validate multiple historical studies, unknown variance, every optimizer regime, or clinical operating characteristics. No platform engine is implemented and no binary/survival task is added.

The reference is independently derived from the normal predictive density and cross-checked against the same closed-form expression attributed to Gravestock & Held (2017) in the research article listed in SOURCE.md. This is a numerical check of the stated formula, not a reproduction of a paper table.

Nine compact evidence files are included. Existing package sources and documentation are referenced by path/hash rather than recopied. No installed packages, downloads, logs, caches or intermediate versions are included. README.md and the manifest itself are excluded from the hash manifest; status.json is not part of this local evidence submission.
