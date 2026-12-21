# B5 run 3: censoring and adaptive pipeline

Result: **31 assertions and 21 required numerical checks passed**,
covering 342 scalar values. Two of the checks come from the short external
follow-up test (external follow-up ending at 4.5 with cut points 0, 5, and at 8
with cut points 0, 3, 9; trial followed to 12): the fit runs, and its censoring
hazards for the intervals external follow-up reaches agree to 1e-9 with the
closed-form count/exposure MLE.

The reference splitter marks a censoring event only at a participant's final
observed time if that participant was censored. Surviving a model cut point
contributes exposure, not a censoring event. In the saved 180-participant fixture
the original code counted 52 external censorings although the original records
contain 27. The repaired implementation counts 27. Interval-specific censoring
hazards agree to 1e-9 with the closed-form count/exposure MLE.
This independently checks the in-house model's terminal-censoring likelihood;
the authors' split-data censoring code is not used as its mathematical oracle.

Three full adaptive fixtures cover compatibility, an external hazard shift and
heavier censoring. They use two parameter draws and 2,048 predictive draws per
external row, with saved seeds. Original production defaults remain 5 and 10,000.
Raw weights are finite and in [0,1]; transformed weights match the explicit
in-house formula. Returned coefficients and SEs match a separate optimizer and
analytic Hessian conditional on those weights. RMST point summaries match direct
survival integration, standardized over the current-trial population.
Repeated calls with the same seed reproduce weights and log-HR exactly.

This is not a null-bias/type-I-error simulation, full-paper reproduction or proof
of equivalence to the authors' different imputation/calibration policies.
Historical flagged study results remain unresolved.

Re-run: `Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R`.
See [datasets](input.json), [settings/seeds](params.json), [references](expected.json),
[results and baseline repairs](actual.json), [comparisons](comparisons.csv),
[session](sessionInfo.txt) and [repair notes](../../code/VALIDATION_NOTES.md).
