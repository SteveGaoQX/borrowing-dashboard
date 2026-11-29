# B8 runs/4: the MEM step of pate(BART) rebuilt from its parts, and its two limits

Status (2026-11-29, Sijia): **passed**, 16 of 16 checks, every comparison exact.

## What is checked

Data and settings:
- data: the smoke-test data-generating process with both arms in every source;
- primary: n = 120;
- `s1`: n = 150, no shift;
- `s2`: n = 150, outcome shift +0.3;
- reduced BART settings.

Reference: the same computation replayed from borrowr's single-source building block `bart()`:
1. the fits are called in the order `pate()` uses the random-number stream: one per source, then one on the pooled data
   of each MEM that has an exchangeable source;
2. the MEM log likelihood is written in `run.R` as the pooled fit plus the separate fits of the non-exchangeable
   sources;
3. the MEM probability is prior × likelihood, normalised;
4. each PATE draw comes from the MEM drawn for it.

Compared exactly, for `exch_prob` 0.5, 1e-20 and 1 − 1e-10:
- the MEM log likelihoods;
- the PATE draws of every MEM;
- the PATE draws of the mixture;
- the MEM probabilities (to 1e-14).

## Result (actual.json)

Every comparison is exact.

| exch_prob | MEM probabilities (both / s2 only / s1 only / none) | PATE mean |
|---|---|---|
| 0.5 | 1, 1.2e-06, 8.2e-09, 5.9e-14 | 0.815 |
| 1e-20 | 1.7e-27, 2.1e-13, 1.4e-15, 1 | 0.816 |
| 1 − 1e-10 | 1, 1.2e-16, 8.2e-19, 5.9e-34 | 0.815 |

- **Limit 1e-20:** the no-borrowing MEM has probability 1 − 2e-13, and the PATE draws equal those of the primary-only
  fit.
- **Limit 1 − 1e-10:** the all-exchangeable MEM has probability 1, and the PATE draws equal those of the fit on all
  sources pooled.
- **Why 1e-20 and not 1e-10:** the log likelihoods differ by up to 30 between MEMs. A prior of 1e-10 still leaves the
  no-borrowing MEM at 0.998.

## Rerun

```
cd codebase/methods/B8_mem_bart/runs/4 && Rscript run.R      # about 35 s
```
