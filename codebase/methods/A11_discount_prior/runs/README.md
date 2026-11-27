# A11 Bayesian discount prior — proposed validated reproducible runs (task 4)

Legacy proposals below use per-run folders. The completed survival check instead follows the maintainer's compact-table requirement: one execution per row, no per-fit folders. Its data/results/rerun instructions are stored once in `../code/jiayue_survival_validation/`. Existing binary/continuous proposals are unchanged.

1. **exists:** `engines/tests/testthat/test-discount-prior.R`, test "bayesDP (method = 'fixed') agrees with the analytic
   engine" — concordant, conflicting and mildly shifted history, Weibull and identity discount functions, 200,000 draws.
   Reference: analytic engine (exact p̂ by quadrature, conjugate posterior); tolerances p̂ 0.01, α 0.02, posterior mean/sd 0.005.
   Re-run 2026-10-19: pass. TODO: copy into `runs/1/`.
2. **exists:** same file, "fixed alpha reproduces the fixed power prior exactly; alpha_max = 0 is no borrowing" —
   reference: PP_FIXED closed form; tolerance 1e-10. Re-run 2026-10-19: pass.
3. **exists (upstream):** bayesDP `tests/testthat/test-main.R`, "bdpbinomial one-arm augmented posterior matches conjugate
   mean" and the bdpnormal conjugate tests (snapshot `codebase/packages/bayesDP/tests`); all 122 upstream expectations pass
   against installed 1.3.8 (2026-10-19). TODO: record seeds and expected values in `runs/3/` (covers continuous).
4. **Completed — survival:** installed `bayesDP::bdpsurvival()` 1.3.8 with `fix_alpha=TRUE`, a fixed seed and a three-interval PWE dataset. All six interval hazard mean/SD comparisons pass three MCSE. The closed-form Gamma reference uses `(a+d)+alpha*(a+d_H)` and `(b+T)+alpha*(b+T_H)`, which is the package's own survival model: it counts the Gamma(a, b) initial prior 1 + alpha times, while the standard power prior (and bayesDP's `bdpbinomial`) counts it once; against the standard form the same draws differ by 17-34 MCSE. So this checks that `bdpsurvival` samples its own model correctly, not that it equals the standard power prior. See `../code/jiayue_survival_validation/README.md` for evidence and rerun commands.
5. **TODO:** operating-characteristic curve for the smoke-test design (n_h = 80, n_c = n_t = 30) over true control rates
   0.15–0.45 by exact enumeration over (x_c, x_t) with the analytic engine (closed-form reference, no Monte Carlo),
   checked against bayesDP at a few grid points (tolerance 0.01).

