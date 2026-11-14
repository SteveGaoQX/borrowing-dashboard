# A6 EB-rMAP — proposed validated reproducible runs (task 4)

1. **exists (to be wired):** MDS-1 M2 — `stat_ai/master_dataset/reference/run_M2_EBrMAP.R`, pinned MAP prior
   `data/mds1_map_priors.csv`, answers `reference/answers/M2_EBrMAP.csv` (75 rows), tolerances
   `reference/tolerances.csv` (w_EB exact ± 0.01 grid step, theta_c_post_mean 1e-10 abs, quantiles 1e-4 abs,
   p_success 1e-6 abs; γ must be 0.80). Deterministic. Caveat: the reference script re-implements the EBrmap beta
   branch on the same RBesT calls, so agreement shows reproducibility of the computation, not independent
   correctness. TODO: copy replicates 1–5 into `runs/1/` and run `EBrmap::EB_rMAP` itself on them.
2. **TODO (runs here):** binary path against an exact base-R computation. For y = 0…n, compute the robust-MAP
   prior predictive as an explicit mixture of beta-binomials (`lchoose + lbeta`), the two-sided p-value and the
   smallest passing w, without RBesT's `preddist`/`pmix`. Input: the smoke example with the MAP mixture pinned; seed
   irrelevant (deterministic). Tolerance: identical weight table; p-values within 1e-10.
3. **TODO (runs here):** count path against the Poisson–gamma closed form (negative-binomial predictive), including a
   vague Gamma with rate ≠ 1 — expected to expose the gamma-branch bug documented in README; acceptance = the
   corrected wrapper matches the closed form to 1e-10.
4. **done (2026-11-14, `runs/4/`):** paper TTE results via the authors' `vignettes/TTE.Rmd` and `03-Sim_TTE.R`
   (review T3-5), fixed seeds as in the scripts, compared with the paper's Table 4 (time-to-event simulation,
   γ = 0.75): 60 of 60 cells within Monte Carlo error (Jiayue, pull request 2). An independent rerun on Rockfish
   agrees (`runs/4/review/`). The one command `Rscript runs/4/run.R` audits the saved results; it does not refit.
5. **TODO:** paper's own binary example — gMAP on `RBesT::AS` with the paper's prior (τ ~ HN(1), μ ~ N(0, 2²)) gives
   ESS(elir) 35.5 vs the paper's 37.7 (MDS-1 adapter measurement); extend to the paper's binary simulation
   (`01-Sim_Bin.R`, γ = 0.8) and compare with its table. Tolerance: Monte Carlo error.
