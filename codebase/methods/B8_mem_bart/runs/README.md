# B8 — proposed validated reproducible runs (task 4)

Each run gets `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md. None assembled yet;
MDS-1 has no B8 method (its outcomes are survival; borrowr is continuous only).

| # | run | input | seed / hyperparameters | trusted reference | tolerance | status |
|---|---|---|---|---|---|---|
| 1 | Package example | `data(adapt)` shipped with borrowr (3 sources, 180 rows, both arms in every source) | `pate(y ~ treatment*x + treatment*I(x^2), estimator = "bayesian_lm", ...)` as in `?pate`; fixed seed | closed form: with a single MEM forced (exch_prob near 0 or 1), the BLM posterior mean of the PATE equals the conjugate normal–inverse-gamma posterior computed independently in base R | 1e-6 on posterior means (analytic part) + MCSE on draws | TODO |
| 2 | Paper ACIC cell | one ACIC-based scenario from Boatman et al. 2021 (supplement Figure 1) via the authors' simulation repository | as in the repository; 100 MC iterations (as in the supplement) | the paper / supplement figure value for that scenario | MC error at 100 iterations; figure-reading precision | TODO — clone github.com/jeffrey-boatman/asymmetric-borrowing-simulation first |
| 3 | MEM probability stability | smoke-test data | BART with nprior ∈ {50, 100, 400}, 10 seeds each | itself (stability) | sd of P(exchangeable) across seeds < 0.05 at the chosen nprior | TODO |
| 4 | Degenerate exchangeability | smoke-test data with both arms in every source | exch_prob → 1e-6 (no borrowing) and → 1 − 1e-6 (full pooling) | BART fit on primary only / on all sources pooled (same seed) | MCSE | TODO |
| 5 | Drift curve | smoke-test DGP, shift of `ec_bad` ∈ {0, 0.25, 0.5, 1, 1.5}, 200 reps | defaults (ntree 200, nprior 100, ndpost 1000) | no-borrowing BART fence (bias, coverage) | MC error | TODO (Rockfish array) |
