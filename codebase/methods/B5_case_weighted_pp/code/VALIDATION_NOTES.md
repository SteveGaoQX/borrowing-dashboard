# B5 existing survival implementation: checks and repairs

The implementation under test is [freq_ppp_repaired.R](freq_ppp_repaired.R): the RWD_survival copy
(../../../own_projects/RWD_survival/R/func/ppp_method/freq_ppp.R, project commit 3740870, which already has repairs 2
and 3 below) with repair 1 and a stop for intervals without external censoring,
in particular `fit_adaptive_ph`, `one_box_p`, `f_p`, `g_c` and
`calc_marginal_rmst`. No replacement production engine was created.
The original repository version is available at Git revision `edf404e`.

## Local source repairs

The source patch is **17 lines added and 23 removed**, including comments:

1. Count a censoring event only on the participant's terminal observed row.
   Previously `1-event` counted surviving a model cut point as censoring.
   In the saved synthetic fixture there are 27 external terminal censorings;
   the original split-data code counted 52. The repaired count is 27 and its
   interval-specific fitted censoring rates match event-count/exposure MLEs.
2. Include time zero and map RMST hazards by physical interval order.
   `survSplit` coefficient labels start at 0 or 1 depending on whether the cut
   vector includes zero. For hazards 0.1/0.4 and a cut at 5, RMST(10) is
   5.24580755559550. The old helper returned 2.69416463803561 with cuts `c(0,5)`
   and labels 1/2, or 3.93469340287367 with cut `5` and labels 0/1.
3. Use `-expm1(-lambda*duration)/lambda` with the zero-hazard limit instead of
   a dimensionful `lambda < 1e-9` approximation. At hazard 1e-12 and horizon
   1e12, the old value was 1e12; the correct value is approximately
   632120558828.558. RMST at horizon zero also returns zero.

The public function arguments and defaults are retained. The in-house choices
are still p_star=1.5, c_star=0.5, q=20, event-interval censoring partitions,
no survivor residual-time imputation and no censoring-log-rate cap.
The original requirement of at least five external censored participants remains.
These choices define the variant being tested; they were not silently changed to
the paper's settings.

## Independent references and recorded outcome

[test-cwpp-survival.R](../../../../engines/tests/testthat/test-cwpp-survival.R)
passes 109 implementation assertions and 91 required numerical checks, covering
2,860 scalar values. Vector comparisons record their worst component and length.
[Runs 1-4](../runs/README.md) save all inputs, settings, seeds, versions,
actual/reference comparisons and tolerances. The 10 additional approximation
diagnostics compare the finite-sample KDE weight with an ideal known-density
Box p-value; they are not mislabeled as deterministic implementation identities.
The existing core survival suite also passes all 216 expectations.

Independent checks use a manually constructed person-interval likelihood,
separate BFGS optimization, an analytic score/Hessian, closed-form censoring MLEs,
known log-exponential density integrals and direct survival integration.
Model-based SE agreement uses absolute tolerance 1e-5 to allow the existing GLM's
default IRLS covariance precision; the GLM algorithm/defaults were not changed.

[reference_authors.R](reference_authors.R) is test-only. It evaluates the
unchanged supplement's shrinkage/discount functions, three KDE scoring statements
and final weighted-GLM expression. It does not implement a new survival engine
or assert full-pipeline equivalence. Parameter mapping is explicit:
`g_c(A,t/2,400) = g_authors(2*A,t)`; p=3 is the supplement's recorded configuration.

## Accuracy flag and unresolved questions

Nine of ten ideal-weight accuracy diagnostics meet the declared absolute target
0.03. At a predictive mode, the ideal Box p-value is 1 and the KDE returns
0.943328857421875 with 65,536 draws and seed 72001. Error 0.056671142578125
exceeds that target. The same draws and KDE statements reproduce the authors'
calculation, so the finite-sample approximation issue is retained explicitly.
The failed diagnostic is present with `passed=FALSE` in run 2's CSV.

The status remains **partially validated**. No historical null-bias study was
rerun; the old study flags are not cleared by these mathematical checks.
The decision is a log-HR Wald test. RMST outputs are standardized point estimates,
not an RMST hypothesis test. SEs condition on fitted weights and do not integrate
weight-estimation uncertainty. Full-paper reproduction, OC calibration, other
project copies, Stan variants and dashboard integration remain pending.
