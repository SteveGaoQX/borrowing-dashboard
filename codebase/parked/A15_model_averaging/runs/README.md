# A15 Model averaging / stacking — proposed validated reproducible runs (task 4)

1. **Completed (2026-11-18):** hdbayes vs exact LOO for conjugate-equivalent models. Fit `glm.post` (≈ no borrowing) and
   `glm.pp` with a0 = 0.5 and 1 on an intercept-only binary control arm (13/30, historical pooled 60/230), large
   draws (4 × 5000), seed 20261019; reference = exact LOO predictive densities and exact pseudo-BMA weights computed
   in closed form (logit-normal priors are not conjugate, so use the same models' numerical integration on a fine
   grid — 1-D, exact to 1e-8). Tolerance: elpd within 0.05, pseudo-BMA weights within 0.01; stacking compared by the
   objective value (within 1e-3), not by the weights.
2. **Existing loo-only reference (not promoted):** `smoke_test.R` Part 1 — exact-LOO vs PSIS-LOO weights for three Beta–Bernoulli
   models (pseudo-BMA max difference 0.007; stacking objective difference 1.3e-5 while weights differ by 0.24).
   Tests loo, not hdbayes. To promote: save inputs and the exact reference as `runs/2/expected.json`.
3. **TODO (Rockfish):** hdbayes's own documented example — E1684 (historical) / E1690 (current) PWE and AFT fits with
   `pseudobma+` (`R/compute_ensemble_weights.R` @examples; vignette on E1684/E1690 RFS per review table). Reference:
   the vignette's printed weights (no paper exists). Tolerance: pseudo-BMA+ weights within 0.02 (Bayesian bootstrap
   noise; fix its seed).
4. **Completed (2026-11-18):** ensemble sampling checks for binary, Gaussian and PWE; 18/18 mean and 27/27 empirical-mixture CDF checks pass. Consolidated evidence: `../code/jiayue_validation/`; settings, scope and reproduction: `../README.md`.
5. **Partially completed (method (b)):** official SPx author code obtained; unmodified core excerpt and full archive inventory saved in `../code/journal_supplement/`. No SPx numerical validation or paper-table reproduction is included. Row splitting and adoption remain maintainer decisions.

## Submitted compact evidence

The completed run 1 and additional scoped Gaussian/PWE checks use one fit/execution per row, not per-fit folders. See `../README.md` and `../code/jiayue_validation/verify.py`. Run 3 remains unperformed. Run 2 remains the existing loo-only check; its proposed per-run-folder promotion is not part of this submission.
