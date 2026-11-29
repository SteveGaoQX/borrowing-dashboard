# B8 runs/3: seed-to-seed stability of the BART MEM probabilities

Status (2026-11-29, Sijia): **the criterion is not met**. P(exchangeable) of the intermediate source varies between
seeds with an SD of 0.18 at the default nprior of 100 (criterion: below 0.05).

## What is checked

borrowr estimates each BART marginal likelihood by averaging over `nprior` draws of prior tree ensembles
(`R/bart.R`), so the MEM probabilities carry Monte Carlo error.

Design:
- data: the smoke-test data-generating process, fixed;
- primary: n = 120;
- `ec_ok`: 150 external controls, no outcome shift;
- `ec_mid`: 150 external controls, outcome shift +0.85, chosen in a pilot so that its probability lies between 0 and 1;
- package defaults: ntree 200, ndpost 1000, `exch_prob` 0.5;
- nprior ∈ {50, 100, 400}, 10 seeds each.

There is no reference outside the package; this is a stability run.

## Result (actual.json)

| nprior | P(ec_ok exch.): mean (SD) | P(ec_mid exch.): mean (SD), range | SD of log BF ec_ok / ec_mid | SD of the PATE mean |
|---|---|---|---|---|
| 50 | 0.9995 (0.0004) | 0.18 (0.18), 0.02–0.57 | 1.29 / 0.88 | 0.062 |
| 100 | 0.9993 (0.0007) | 0.33 (0.18), 0.06–0.63 | 1.10 / 0.51 | 0.062 |
| 400 | 0.9996 (0.0002) | 0.28 (0.11), 0.13–0.49 | 0.45 / 0.35 | 0.037 |

- **Each log Bayes factor** compares the MEM in which only that source is exchangeable with the no-borrowing MEM.
- **The clearly exchangeable source** (`ec_ok`) has probability 0.999 at every nprior. Its log Bayes factor still
  varies by an SD of 1.1 at nprior 100.
- **The intermediate source**, with the default nprior, ranges from 0.06 to 0.63 between seeds. With 400 prior
  ensembles the SD of its probability falls to 0.11 and that of the log Bayes factors to 0.35–0.45.
- **The PATE posterior mean** varies by an SD of 0.06 between seeds at nprior 100 and 0.04 at 400.

## Rerun

```
cd codebase/methods/B8_mem_bart/runs/3 && Rscript run.R      # about 15 min on 2 cores; resumes from cache/ if interrupted
```
