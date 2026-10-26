# A5 MAP / robust MAP — proposed validated reproducible runs (task 4)

1. **exists:** `engines/tests/testthat/test-reference-runs.R` — "RBesT introduction vignette (ankylosing spondylitis
   placebo MAP) is reproduced": 8 studies, vignette seed; reference = vignette numbers (τ mean 0.387 ± 0.04,
   predictive mean 0.258 ± 0.01, ESS elir 35 / moment 23 / morita 82 (± 3 / 3 / 10), robust ESS 25 ± 3,
   P(RD > 0) = 0.9915 ± 0.005). Binary. Runs on this Mac (RBesT precompiled).
2. **exists:** same file — "RMAP engine on the vignette dataset agrees with the direct RBesT calls" (engine plumbing vs
   package), and `test-package-engines.R` — posterior informative weight falls under prior-data conflict.
3. **exists (to be wired as a run):** MDS-1 M3 Mix50 — `stat_ai/master_dataset/reference/run_M3_Mix50.R` with the
   pinned MAP prior `data/mds1_map_priors.csv`, answers `reference/answers/M3_Mix50.csv` (75 rows) and tolerances in
   `reference/tolerances.csv` (e.g. w_rob_post 1e-9 abs, theta_c_hat 1e-9 abs, quantiles 1e-4 abs, p_superiority
   1e-6 abs). Deterministic (no RNG). TODO: copy replicates 1–5 into `runs/3/` and run through the platform engine
   with the pinned prior.
4. **TODO (runs here):** closed-form conjugate check of the mixture update. Input = smoke example with the MAP mixture
   pinned to the values in `smoke_result.json`; reference = beta-binomial reweighting computed in base R (already
   done inside `smoke_test.R`: posterior robust weight and mean agree to < 1e-8). Tolerance 1e-8 absolute.
5. **TODO (Rockfish):** review T3-2 — RBesT vs hdbayes `glm.rmap` on binary, continuous and count with the same data,
   vague component and matched weight (RBesT vague weight w ↔ hdbayes `w` = 1 − w). Tolerance: posterior mean within
   3 × MCSE; posterior mixture weight within 0.02 (hdbayes estimates it by bridge sampling).
