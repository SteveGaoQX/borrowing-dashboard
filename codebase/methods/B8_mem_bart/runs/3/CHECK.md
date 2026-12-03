# B8 runs/3: seed-to-seed stability of the BART MEM probabilities

Result: not passed. At the default nprior of 100, P(exchangeable) of the intermediate source has an SD of 0.18 between
seeds (criterion: below 0.05; range 0.06–0.63). At nprior 400 the SD is 0.11.

borrowr estimates each BART marginal likelihood by averaging over `nprior` draws of prior tree ensembles
(`R/bart.R`), so the MEM probabilities carry Monte Carlo error. There is no outside reference; this checks stability.
Data fixed from the smoke-test DGP: primary n = 120; `ec_ok` 150 external controls with no shift; `ec_mid` 150 with an
outcome shift of +0.85 (picked so its probability is between 0 and 1). Package defaults (ntree 200, ndpost 1000,
`exch_prob` 0.5), nprior ∈ {50, 100, 400}, 10 seeds each.

| nprior | P(ec_ok): mean (SD) | P(ec_mid): mean (SD), range | SD of log BF ec_ok / ec_mid | SD of the PATE mean |
|---|---|---|---|---|
| 50 | 0.9995 (0.0004) | 0.18 (0.18), 0.02–0.57 | 1.29 / 0.88 | 0.062 |
| 100 | 0.9993 (0.0007) | 0.33 (0.18), 0.06–0.63 | 1.10 / 0.51 | 0.062 |
| 400 | 0.9996 (0.0002) | 0.28 (0.11), 0.13–0.49 | 0.45 / 0.35 | 0.037 |

The clearly exchangeable source stays at 0.999 although its log Bayes factor (against no borrowing) varies with SD 1.1.

Rerun: `cd codebase/methods/B8_mem_bart/runs/3 && Rscript run.R` (about 15 min on 2 cores; resumes from cache/)
