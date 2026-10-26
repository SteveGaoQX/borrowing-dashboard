# A2 — proposed validated reproducible runs

| # | Input | Fixed settings | Trusted reference | Tolerance | State |
|---|---|---|---|---|---|
| 1 | one historical study 40/150; current control 9/30, treatment 30/60 | a0 ~ Beta(1,1), Beta(1,1); seed 11; 40000 draws, 4000 burn-in | second and third implementations: NPP `BerNPP_MCMC` and BayesPPD `two.grp.random.a0` vs the quadrature reference | p_c mean 0.01, a0 mean 0.03 | **exists:** `engines/tests/testthat/test-package-engines.R` |
| 2 | example dataset (30/100, 20/80 → 9/30) | grid 501 vs 4001 | internal consistency (grid refinement) | 1e-4 on p_c, 1e-3 on a0 | **exists:** `engines/tests/testthat/test-npp-quadrature.R` |
| 3 | smoke example 20/80 → 13/30 | a0 ~ Beta(1,1) | closed-form 1-D `integrate()` of the analytic a0 posterior (independent code path) | 1e-6 | TODO (already computed in `smoke_test.R`: agreement 1.5e-7) |
| 4 | T2 C5: Bernoulli, n0 ∈ {50, 200, 1000}, a0 grid 0.05…1 | Beta(1,1) initial | analytic log C(a0) = lbeta curve vs hdbayes bridge sampling, BayesPPD, npowerPrioR | stated per estimator vs MCSE | TODO (Rockfish for hdbayes / npowerPrioR) |
| 5 | C7: normal linear model, hdbayes `lm.npp` vs NPP `LMNPP_MCMC` | a0 ∈ [0.05, 1] (improper-prior lower bound) | second implementation | within MCSE | TODO (Rockfish) |

Python round-trip (`tests/test_engine_roundtrip.py`, cited in methods.yaml) reproduces the R quadrature engine to 1e-8 —
a re-implementation check, listed here for completeness.

MDS-1: no A2 reference. M4_PIP is a mixture prior with a prior-predictive weight (Egidi et al. 2022), not an NPP.
