# B4 PS-SAM runs

Each `runs/<k>/` has input.json, params.json, seed.txt, expected.json, actual.json, CHECK.md and its script. runs/1, 2,
3 and 6 share `common.R`, which sources the engine files; runs/4 has its own simulation code. SAMprior 3.0.0, RBesT
1.12.0, MatchIt 4.8.1 (engines/renv.lock); `engines/tests/testthat/test-ps-sam.R` passes. actual.json `pass` covers
every criterion of expected.json.

| k | run | reference and tolerance | result |
|---|---|---|---|
| 1 | PS step: `PS_prior` Weighting, 4 datasets × 2 trim ranges | base-R recomputation (glm PS, trimming, odds weights, Kish n*) and SAMprior::PS_prior; 1e-10 | passed, 42/42, every difference 0 |
| 2 | SAM step: weight and posterior | closed-form LRT weight, SAMprior::SAM_weight / SAM_prior, RBesT::postmix / ess; 1e-12 to 1e-8 | passed, 24/24, largest 3.6e-15 |
| 3 | degenerate weights w = 1 and w = 0 | conjugate updates and the NO_BORROW engine; 1e-10 | passed, 11/11, largest 1.4e-11 (no example dataset has a constant PS, so that case is not included) |
| 4 | Zhao et al. 2025 section 3 simulation | Table A1 and the bars of Figures 1-4 and A1; 3 combined SE | partially reproduced (`pass: false`): 38 internal checks pass; 3 of 14 groups of paper numbers agree in full; MSE 48/96, EPSS 81/96, PS-CP not reproduced |
| 6 | RWD_lang's PS_SAM block (exp 26, seed 1) | the block run verbatim with SAMprior 2.0.0; 1e-10 | passed, 10/10, largest 6.7e-16 |
| 5 | survival PS-SAM (T5-7) | unit weights = `SAM_prior.gammaMix`; balance and w limits | not done (out of scope for v1) |
