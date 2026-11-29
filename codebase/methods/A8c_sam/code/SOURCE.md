# SAM survival: minimal numerical repair note

The engine is the original [SAM_survival.R](../../../own_projects/RWD_survival/R/func/SAM_survival.R).
It comes from RWD_survival (recorded project commit `68558ef`, 2025-07-22).
Its unpatched version is available in this repository at `edf404e`, Git blob
`e24081d967419dd6c9cb68fcae90512932a10a71`. The validation runner reads that revision
to reproduce the original failures.

Three localized fixes were merged directly into the script on 2026-11-29:

1. Calculate the same SAM LRT using log likelihood ratios instead of a ratio of
   Gamma densities. The stress fixture previously failed with a nonfinite weight;
   the repaired weight is `0.401318346020604` versus reference `0.401318346020623`.
2. Use exact zero mixture weights, removing the artificial `1e-300` mass.
3. Sample and compare log hazards, using `Gamma(a)=Gamma(a+1)*U^(1/a)` when `a<1`.
   For the zero-current-events fixture at seed 123, ordinary draws gave probability
   `0.3751` because of false zero ties. The repair gives `0.4927` versus exact
   `0.500001024875328` (10,000 draws).

The patch is **32 added and 13 removed lines**, including comments. Existing
function arguments, return fields, default priors, 10,000 draws and cutoff 0.95
are unchanged. The numeric `sample_posterior` API is retained through a wrapper
around the log-draw helper. The broader engine rewrite and its new options,
diagnostics and guards were removed.

The [test file](../../../../engines/tests/testthat/test-sam-survival.R) sources
this script directly in an isolated environment, supplying the original RBesT
and SAMprior bindings. [Run 1](../runs/1/CHECK.md) passes 413 assertions and all
384 independent numerical comparisons across 11 end-to-end scenarios.
The model remains exponential with independent censoring, `Gamma(D_h,T_h)`
historical prior, fixed Gamma(0.001,0.001) vague control prior and conditional
inference at the fitted SAM weight. Historical events/exposures must be positive;
the original input-handling contract is retained.

Dashboard registration, PWE/Weibull, SI Table S4 and OC calibration remain pending.
