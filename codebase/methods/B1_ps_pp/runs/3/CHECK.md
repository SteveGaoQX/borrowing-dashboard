# B1 runs/3: beastt's own tests for the binary, normal and Weibull routes

Result: partly passed, 46 of 56 tests (beastt 0.0.3 from CRAN, the tests of the vendored snapshot). Every test that
compares beastt with the package's reference code (closed forms, optim() fits of the Weibull power prior, separately
written Stan models for the normal and Weibull posteriors) passes, except two MCMC tests on Cannon.

Not passed:
- 8 tests that expect an error for invalid input: a binary response that is not 0/1, a non-numeric or non-positive
  response, an event indicator that is not 0/1, a negative external SD. beastt 0.0.3 does not check these and returns
  a prior or posterior anyway. The checks were added after 0.0.3 (e.g. `R/pwr_prior.R` line 83, `R/post.R` lines 189,
  341 and 353 of the snapshot).
- `calc_post_norm` fourth and sixth case on Cannon (both pass on R 4.3.3). The test requires the posterior mean to be
  within 0.0002 of 100,000 Stan draws, whose Monte Carlo SE is 0.00009, so the limit is 2.1 SEs. With seeds 1–5 and 123
  the difference was 0.3–2.4 SEs, so these two (same data and seed) fail by chance in about 3 % of runs.

Rerun: `cd codebase/methods/B1_ps_pp/runs/3 && Rscript run.R` (about 15 min; three Stan models are compiled)
