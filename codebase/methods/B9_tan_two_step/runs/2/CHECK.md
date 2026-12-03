# B9 runs/2: the Cox two-step (TAN_method) against a weighted Cox model written in base R

Result: passed, 7 of 7 checks. With coxph converged to 1e-14, the log-HR and SE equal ours to 8e-15. TAN_method itself
(coxph defaults) agrees to 4e-9 for the log-HR, 6e-10 for w and 2e-8 for the RMST difference. The gap comes from
coxph stopping at a relative change of 1e-9 in the log partial likelihood.

With non-integer weights coxph returns the robust (sandwich) SE unless `robust = FALSE`. So TAN_method's SE is our
sandwich SE, not the model-based 1/√I: here 0.963 of it (median; 0.918–1.016), with no decision changed. The chosen
exponential version uses the model-based SE.

Data: the 20 data sets of runs/1, c = 10, one-sided α = 0.025, τ = 24.

Rerun: `cd codebase/methods/B9_tan_two_step/runs/2 && Rscript run.R` (a few seconds)
