# B8 — proposed validated reproducible runs (task 4)

Each run gets `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md. runs/2 is done (see below);
MDS-1 has no B8 method (its outcomes are survival; borrowr is continuous only).

| # | run | input | seed / hyperparameters | trusted reference | tolerance | status |
|---|---|---|---|---|---|---|
| 1 | Package example | `data(adapt)` shipped with borrowr (3 sources, 180 rows, both arms in every source) | `pate(y ~ treatment*x + treatment*I(x^2), estimator = "bayesian_lm", ...)` as in `?pate`; fixed seed | closed form: with a single MEM forced (exch_prob near 0 or 1), the BLM posterior mean of the PATE equals the conjugate normal–inverse-gamma posterior computed independently in base R | 1e-6 on posterior means (analytic part) + MCSE on draws | TODO |
| 2 | Paper Figure 1 (Simulation Part 1) | the authors' `main_sim()` (code/authors_sim, commit f17300f), paper scenarios 1–3 = code scenarios 1, 3, 4, δ = −2.5…2.5 | 1,000 replicates per point, as in the paper; seeds in runs/2/seed.txt | Figure 1, page 8 of arXiv 2003.09680 (read off the plot, `expected.json`) | reading error ±0.02 + MC error | **done, reproduced** (Sijia 2026-11-16, Harvard Cannon): every compared point within 0.056, most within 0.02. See runs/2/CHECK.md |
| 2b | Paper ACIC cell (Simulation Part 2) | one ACIC 2016 scenario via the authors' `acic_sim()` | 100 MC iterations (as in the supplement) | supplement Figure 1 | MC error at 100 iterations; figure-reading precision | TODO — needs the `aciccomp2016` package |
| 3 | MEM probability stability | smoke-test data | BART with nprior ∈ {50, 100, 400}, 10 seeds each | itself (stability) | sd of P(exchangeable) across seeds < 0.05 at the chosen nprior | TODO |
| 4 | Degenerate exchangeability | smoke-test data with both arms in every source | exch_prob → 1e-6 (no borrowing) and → 1 − 1e-6 (full pooling) | BART fit on primary only / on all sources pooled (same seed) | MCSE | TODO |
| 5 | Drift curve | smoke-test DGP, shift of `ec_bad` ∈ {0, 0.25, 0.5, 1, 1.5}, 200 reps | defaults (ntree 200, nprior 100, ndpost 1000) | no-borrowing BART fence (bias, coverage) | MC error | TODO (Rockfish array) |
