# A4 Commensurate prior — proposed validated reproducible runs (task 4)

Each run: saved input, fixed seed and hyperparameters, a trusted reference and a tolerance. Status as of 2026-10-19.

1. **exists:** `engines/tests/testthat/test-commensurate.R` — "psborrow2 (CmdStan) agrees with the rstan engine on the
   same model". Input: external 30% vs current 30% (concordant) and external 70% vs current 30% (conflict);
   4 chains × 5000 draws. Reference: psborrow2 0.0.5.1 (second implementation, CmdStan 2.40.0). Tolerance: p_c mean
   within 0.01, RD mean within 0.012, sd of p_c within 0.01, log posterior-median τ within 0.5. Ran on Rockfish
   (job 32154842, 2026-10-18, 27/27 assertions). To promote into `runs/1/`: copy input/params/seed and the Rockfish
   output into input.json / params.json / expected.json / actual.json.
2. **exists:** same file — fixed-τ limits. τ = 1e6 reproduces the pooled fit and τ = 1e-6 the current-only fit of
   the same Stan program within 0.01 / 0.015 on the p_c mean (Rockfish and CI run 39139331784, 2026-10-18).
   Reference: degenerate limits (pooling / no borrowing).
3. **TODO (Rockfish):** review T3-1, the one alignable configuration across definitions. Binary, a single historical
   data set, intercept-only; hdbayes `glm.commensurate(p.spike = 0, slab.mean = 0, slab.sd = s)` vs psborrow2
   `borrowing_hierarchical_commensurate("ext", prior_half_normal(0, s))`; compare hdbayes β[1] with psborrow2 α[1].
   Data: historical 60/230, current control 13/30 (no treatment arm, or treatment fixed). Seed 20261019,
   4 × 5000 draws. Tolerance: MCSE-based (|Δ mean| < 3 × combined MCSE).
4. **TODO (runs here):** psBayesborrow limits against closed form. A flat prior on the log-odds is the Haldane
   Beta(0, 0) on p, so with `noborrow` the control posterior is exactly Beta(13, 17) and with `fullborrow`
   Beta(73, 187). Input = smoke-test data, seed 20261019, 4 chains × 10000 iterations, balanced dummy covariate.
   Tolerance: |posterior mean p_c − closed form| < 3 × MCSE (smoke values 0.4355 vs 0.4333 and 0.2804 vs 0.2808).
   This validates psBayesborrow's plumbing, not the commensurate step.
5. **TODO (Rockfish):** MDS-1 View A (`stat_ai/master_dataset/data/mds1_counts.csv`, four external studies pooled,
   replicates 1–5, three settings) through the platform engine and psborrow2. Reference: psborrow2 (second
   implementation) for the posterior; `truth/mds1_truth.json` for the risk-difference estimand (bias, not agreement).
   MDS-1 has no commensurate reference script, so a tolerance file must be written (suggest the run-1 tolerances).
