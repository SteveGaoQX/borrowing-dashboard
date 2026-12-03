# B9 runs/1: the exponential two-step against numerical fits of the same model

Result: passed, 11 of 11 checks. On 20 data sets (w from 0.002 to 0.87), `tan_exp_twostep` gives the step-1 and step-2
log-HR and SE of the Poisson GLM and of survreg (exponential) with the same weights (largest difference 1.6e-12).
c = 0 gives full pooling and c = 1e6 the concurrent trial alone (2e-15). The RMST difference equals the numerical
integral (9e-15).

The step-2 SE is the model-based √(1/D1w + 1/D0w): it treats w as known, as the paper does.

The GLM SE is taken after a refit from glm's own estimate: glm's vcov lags one iteration and is otherwise off by 1e-8.

Data: the smoke-test generator (150 treated, 75 + 150 controls), seeds 20261019 + 0…19, external drift 0.8, 1, 1.1,
1.5 in turn; c = 10, τ = 24.

Rerun: `cd codebase/methods/B9_tan_two_step/runs/1 && Rscript run.R` (a few seconds)
