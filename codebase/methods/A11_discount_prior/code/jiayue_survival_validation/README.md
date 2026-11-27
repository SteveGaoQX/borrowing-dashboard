# A11 — Bayesian discount prior: fixed-alpha survival validation

Completed locally on 2026-11-17; packaged for maintainer review on 2026-11-18. **Requested fixed-alpha PWE numerical check: passed.**

## Requirement and result

Run `bayesDP::bdpsurvival()` on a small piecewise-exponential (PWE) dataset, fix alpha and the random seed, and compare interval hazard posteriors against independently calculated Gamma–exponential closed forms within three Monte Carlo standard errors (MCSE).

The installed bayesDP **1.3.8** was called through its native namespace without modifying package functions. All **6/6 interval checks** pass: posterior mean and standard deviation for each of three time intervals. A supplementary survival-probability mean check at time 5 also passes against an independent Gamma Laplace-transform calculation.

## Data, settings and reference

One arm, 12 current and 12 historical subjects, with events and right censoring. Interval boundaries are 2 and 4. `fix_alpha=TRUE`, `alpha_max=0.4`, `a0=b0=0.1`, `method="fixed"`, and `discount_function="weibull"` are explicit. Seed **20261116** is retained for reproducibility; the installed-package execution date is 2026-11-17. There are **2,000,000 independent Gamma draws**, rather than correlated Markov-chain samples.

For interval j, let d_j/T_j be current events/exposure, d_Hj/T_Hj historical events/exposure, and a/b initial Gamma shape/rate. The closed-form reference follows bayesDP's implemented combination of current and discounted historical posterior parameters:

```text
shape_j = (a + d_j) + alpha * (a + d_Hj)
rate_j  = (b + T_j) + alpha * (b + T_Hj)
lambda_j ~ Gamma(shape_j, rate_j)
```

Thus the reference explicitly includes the initial prior in each cohort's posterior before discounting the historical parameters. Package hazard draws also include a numerical shift of 1e-12; the reference accounts for it. This report validates this stated package-model formula.

Subject-level input is saved once. Events and exposure are calculated independently by intersecting each observed follow-up with each interval; they are then checked against the package's split data. Hazard mean and SD references are shape/rate and sqrt(shape)/rate. Mean MCSE uses exact Gamma variance/n. SD MCSE uses the Gamma fourth central moment and the asymptotic delta method, with n=2,000,000. The threshold is three MCSE, fixed before comparing results.

At time 5, survival is exp(-2*lambda_1 - 2*lambda_2 - lambda_3). Its exact mean and variance are computed from products of Gamma Laplace transforms. The package transformation is also checked draw by draw to 1e-12.

## Inspect or reproduce

From the repository root, audit saved evidence without new sampling:

```sh
python3 codebase/methods/A11_discount_prior/code/jiayue_survival_validation/verify.py
```

With installed bayesDP 1.3.8 visible to R, reproduce the experiment into an empty output directory outside the checkout:

```sh
Rscript codebase/methods/A11_discount_prior/code/jiayue_survival_validation/run.R /absolute/path/to/new-output
```

Exact random-number replay can depend on the R/package/platform versions. Assess new output with the stated three-MCSE criterion. The saved audit checks input statistics, closed-form arithmetic, thresholds, retained summaries and hashes; it does not regenerate raw draws. Raw draws are not submitted.

## Evidence layout and scope

- `input.csv`: participant data, stored once.
- `sufficient_statistics.csv`: events/exposure per interval and cohort.
- `fits.csv`: one execution, one row; seed, settings and elapsed time.
- `comparisons.csv`: six hazard mean/SD comparisons.
- `survival_comparison.csv`: supplementary survival-mean comparison.
- `environment.json`: actual execution versions.
- `run.R`, `verify.py`: rerun and saved-evidence audit.
- `SOURCE.md`: existing source paths, commit/version and provenance.
- `MANIFEST_SHA256.json`: immutable evidence hashes, excluding README.md, status.json and itself.

This submission addresses only the fixed-alpha survival check in A11 runs/README.md item 4. It does not claim validation of data-adaptive alpha, every survival setting, paper-table reproduction or platform integration. No existing package files, installed documentation, intermediate results, caches, logs, raw draws or per-fit folders are included. The numerical evidence directory contains 11 files. The submission also updates the existing method README, runs index and status.json, for 14 changed files under A11 only.
