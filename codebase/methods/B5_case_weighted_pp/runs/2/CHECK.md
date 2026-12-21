# B5 run 2: compatibility weights and transformations

Result: **27 assertions and 27 required numerical checks passed**.
There are also **10 finite-KDE accuracy diagnostics; one misses its target**.

With fixed covariates and hazards, the existing `one_box_p` samples
`Y=min(T_event,T_censor) ~ Exp(r_event+r_censor)` and scores the density of
`W=log(Y)`. Its known density is `f_W(w)=r*exp(w)*exp(-r*exp(w))`.
For `z=r*Y`, the two equal-density roots satisfy `z*exp(-z)=constant`;
the ideal Box p-value is `1-exp(-z_low)+exp(-z_high)`.
That reference agrees with separate numerical integration to 1e-9.

Two interval/covariate configurations and scaled times 0.05, 0.3, 1, 2 and 5
are checked using 65,536 predictive draws, seeds 72000/72001.
The existing KDE calculation agrees with the authors' three original scoring
statements on identical predictive draws within 1/65536.
Shrinkage and discount functions also agree with the supplement's expressions;
the parameter mapping is `g_c(A,t/2,400)=g_authors(2*A,t)`.

## Retained approximation flag

For `interval_1_z_1`, the observation is at the ideal predictive mode:

| Quantity | Value |
|---|---|
| Ideal Box p-value | 1 |
| KDE result | 0.943328857421875 |
| Absolute error | 0.056671142578125 |
| Declared accuracy target | 0.03 |
| Target met | **No** |

The diagnostic remains `required=FALSE, passed=FALSE` in the CSV. Exact
agreement with the finite KDE implementation is a correctness check; closeness
to the ideal known-density value is a separate approximation assessment.
The failed accuracy target is not hidden or counted as a passing check.
No claim is made that the default 10,000-draw KDE weights are exact.

Re-run: `Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R`.
See [inputs](input.json), [settings/seeds](params.json), [reference values](expected.json),
[results](actual.json), [all comparisons](comparisons.csv), [session](sessionInfo.txt)
and [limitations](../../code/VALIDATION_NOTES.md).
