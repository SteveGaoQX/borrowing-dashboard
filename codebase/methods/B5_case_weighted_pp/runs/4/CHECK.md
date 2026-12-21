# B5 run 4: RMST integration and invariances

Result: **21 assertions and 20 required numerical checks passed**,
covering 22 scalar values.

The RMST helper is compared with independent numerical integration of
`exp(-cumulative_hazard(t)*exp(eta))`. Cases cover both zero-/one-based coefficient
labels, cut vectors with/without zero, unequal hazards, heterogeneous covariates,
and horizons 0, 2, 5 and 10. Normal-scale agreement is within 1e-8.

For hazards 0.1/0.4 with a cut at 5, exact RMST(10) is 5.24580755559550:

| Case | Original | Repaired/reference |
|---|---|---|
| Cuts c(0,5), coefficient labels 1/2 | 2.69416463803561 | 5.24580755559550 |
| Cut 5, coefficient labels 0/1 | 3.93469340287367 | 5.24580755559550 |
| Hazard 1e-12, horizon 1e12 | 1e12 | approximately 632120558828.558 |

The last case demonstrates why a small dimensional hazard alone does not justify
replacing the exponential integral by a rectangle. The repair uses `expm1` and
the exact zero-hazard limit. Its declared absolute tolerance in this large-scale
case is 0.001. Consistent time/hazard rescaling is checked.

With deterministic subject-specific weights supplied only in the test harness,
permuting raw records preserves log-HR and standardized RMST. The existing public
function arguments are unchanged. This does not demand identical random weights
under permutations when predictive random draws are assigned in a different order.

Re-run: `Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R`.
See [inputs](input.json), [settings](params.json), [reference values](expected.json),
[results and source-repair evidence](actual.json), [comparisons](comparisons.csv),
[session](sessionInfo.txt) and [notes](../../code/VALIDATION_NOTES.md).
