# A7 BHM / EXNEX — proposed validated reproducible runs (task 4)

1. **TODO (runs here):** Neuenschwander et al. 2016 sarcoma example (Chugh 2009 data:
   n = 15, 13, 12, 28, 29, 29, 26, 5, 2, 20; r = 2, 0, 1, 6, 7, 3, 5, 1, 0, 3; Appendix 5.3 priors, two EX components,
   w = (0.5, 0, 0.5)) — inputs transcribed in `codebase/packages/bhmbasket/vignettes/reproduceExNex.Rmd`. Run
   bhmbasket and OncoBayes2 with seed 123 (vignette) and 5e4 iterations. Reference: the paper's appendix table
   (paper paywalled — needs the PDF) and the second implementation. Tolerance: posterior means within 0.01 and EX
   probabilities within 0.02 (to be confirmed against MCSE).
2. **TODO (runs here):** degenerate limits with OncoBayes2. p_EX = 1 for all strata vs RBesT gMAP MAC (BHM; smoke
   already 0.328 vs 0.330 on the current stratum); p_EX = 1e-6 vs independent Beta-binomial-style per-stratum fits
   under the NEX prior (stratified; reference = 1-D numerical integration of logit-normal × binomial, closed to 1e-8).
   Tolerance: 3 × MCSE.
3. **TODO (runs here):** MAP = MAC identity. RBesT two-step (MAP prior → postmix) vs RBesT MAC on the smoke data with
   4 chains × 20000 iterations; reference = the identity itself. Tolerance: posterior mean within 3 × MCSE + the
   automixfit approximation error (measure by `mixfit` diagnostics).
4. **TODO (Rockfish):** three-way BHM agreement — RBesT gMAP vs hdbayes `glm.bhm` vs historicalborrow (continuous
   endpoint; historicalborrow is JAGS and loads here, hdbayes needs Rockfish) — review T3.
5. **TODO (Rockfish):** exnexstan `p_mix` check — fit `exnex.stan` with p_exch = 0.2 and compare its `p_mix` with the
   posterior EX probability computed from the indicator-marginalised draws (and with OncoBayes2 `beta_EX_prob`);
   expected to show the swapped prior weights documented in README.
