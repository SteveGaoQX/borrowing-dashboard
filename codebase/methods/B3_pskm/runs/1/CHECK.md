# B3 runs/1: one stratum and no borrowing reduce to standard survival analysis

Result: partly passed, 6 of 7 checks. psrwe equals the survival package for the KM estimate and its Greenwood SE, the
log-rank O − E and its SD, and the RMST difference (largest difference 2.1e-14). Its naive RMST SE is too large by a
median 0.8 % (0.01–3.2 %, 20 data sets).

Cause, in `rwe_rmst()` (R/psrwe_survrmst.R): the variance is Σ_{u ≤ τ} (∫_u^τ S)² d / {Y (Y − d)}, but the area of the
last piece is S(τ) (t′ − τ) with t′ the first event time after τ, so the integral runs to t′ instead of τ. survfit's
formula with that upper limit equals psrwe exactly (check 7). The point estimate is not affected. This is the
0.6454 vs 0.6385 seen in smoke_test.R. In runs/3 it changes the RMST rejection rates by at most 0.003.

Data: the smoke-test generator (75 + 75 current, 200 external controls), 20 seeds, τ = 12, `nstrata = 1`,
`total_borrow = 0`. Tolerance 1e-10.

Rerun: `cd codebase/methods/B3_pskm/runs/1 && Rscript run.R` (about 1 min)
