# B8 runs/4: the MEM step of pate(BART) rebuilt from its parts, and its two limits

Result: passed, 16 of 16 checks, every comparison exact.

Data: smoke-test DGP with both arms in every source: primary n = 120, `s1` n = 150 with no shift, `s2` n = 150 with
shift +0.3; reduced BART settings. Reference: the same computation replayed from borrowr's single-source `bart()`,
calling the fits in the order `pate()` uses the random numbers (each source, then the pooled data of each MEM with an
exchangeable source); MEM log likelihood = pooled fit + separate fits of the non-exchangeable sources; MEM probability
= prior × likelihood, normalised; each PATE draw from the MEM drawn for it. Compared for `exch_prob` 0.5, 1e-20 and
1 − 1e-10: MEM log likelihoods, PATE draws of every MEM and of the mixture, MEM probabilities (1e-14).

| exch_prob | MEM probabilities (both / s2 only / s1 only / none) | PATE mean |
|---|---|---|
| 0.5 | 1, 1.2e-06, 8.2e-09, 5.9e-14 | 0.815 |
| 1e-20 | 1.7e-27, 2.1e-13, 1.4e-15, 1 | 0.816 |
| 1 − 1e-10 | 1, 1.2e-16, 8.2e-19, 5.9e-34 | 0.815 |

At 1e-20 the PATE draws equal the primary-only fit; at 1 − 1e-10 they equal the fit on all sources pooled. 1e-10 is
not small enough for the lower limit: the log likelihoods differ by up to 30, so the no-borrowing MEM is still 0.998.

Rerun: `cd codebase/methods/B8_mem_bart/runs/4 && Rscript run.R` (about 35 s)
