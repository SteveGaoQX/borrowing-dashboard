# B5 run 1: conditional weighted survival likelihood

Result: **28 assertions passed; 25 required numerical checks passed**,
covering 2,434 scalar values. R 4.5.2, survival 3.8.3, MASS 7.3.65, ks 1.15.3.

The existing function is exercised on the saved synthetic participant data.
Test-only substitutions fix external weights at 0, 0.25 or 1 and disable the
global discount for those cases; current-trial rows retain weight 1.
This isolates the actual final fitting path without adding a new engine API.

The independent reference splits records without `survSplit` and optimizes
`sum_i w_i*(T_i*exp(X_i beta)-D_i*X_i beta)` by BFGS with an analytic gradient.
The likelihood agrees with raw participant-level survival contributions.
Coefficients agree to 1e-6, likelihood score to 1e-5, and model-based log-HR SE
to 1e-5 against the inverse analytic Hessian. That SE tolerance accounts for the
existing GLM's default IRLS covariance precision. Wald intervals agree to 1e-12.
The authors' unchanged final GLM expression also agrees in log-HR to 1e-10.

These are conditional weighted-likelihood/Wald checks, not exact Bayesian
posterior inference, weight-uncertainty inference or coverage calibration.
Every vector assertion checks all components; the CSV saves its worst component
and the number of values compared.

Re-run all four runs from the repository root:

```sh
Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R
```

See [inputs](input.json), [parameters](params.json), [expected values](expected.json),
[actual results](actual.json), [comparisons](comparisons.csv), [session](sessionInfo.txt)
and [source/repair notes](../../code/VALIDATION_NOTES.md).
