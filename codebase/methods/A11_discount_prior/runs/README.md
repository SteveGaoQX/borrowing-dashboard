# A11 Bayesian discount prior — proposed validated reproducible runs (task 4)

Each run gets `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md. None is saved here yet.

1. **exists:** `engines/tests/testthat/test-discount-prior.R`, test "bayesDP (method = 'fixed') agrees with the analytic
   engine" — concordant, conflicting and mildly shifted history, Weibull and identity discount functions, 200,000 draws.
   Reference: analytic engine (exact p̂ by quadrature, conjugate posterior); tolerances p̂ 0.01, α 0.02, posterior mean/sd 0.005.
   Re-run 2026-10-19: pass. TODO: copy into `runs/1/`.
2. **exists:** same file, "fixed alpha reproduces the fixed power prior exactly; alpha_max = 0 is no borrowing" —
   reference: PP_FIXED closed form; tolerance 1e-10. Re-run 2026-10-19: pass.
3. **exists (upstream):** bayesDP `tests/testthat/test-main.R`, "bdpbinomial one-arm augmented posterior matches conjugate
   mean" and the bdpnormal conjugate tests (snapshot `codebase/packages/bayesDP/tests`); all 122 upstream expectations pass
   against installed 1.3.8 (2026-10-19). TODO: record seeds and expected values in `runs/3/` (covers continuous).
4. **TODO:** survival — `bdpsurvival` with `fix_alpha = TRUE` on a small piecewise-exponential dataset; reference: the
   gamma–exponential conjugate posterior per interval with α·(historical events, exposure); fixed seed; tolerance 3 MC SE.
5. **TODO:** operating-characteristic curve for the smoke-test design (n_h = 80, n_c = n_t = 30) over true control rates
   0.15–0.45 by exact enumeration over (x_c, x_t) with the analytic engine (closed-form reference, no Monte Carlo),
   checked against bayesDP at a few grid points (tolerance 0.01).
