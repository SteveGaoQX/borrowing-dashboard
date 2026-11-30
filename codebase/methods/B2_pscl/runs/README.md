# B2 PSCL runs

Each `runs/<k>/` has input.json, params.json, seed.txt, expected.json, actual.json, CHECK.md and its script. runs/1, 2,
3, 5 and 6 share `common.R`, which sources the engine files. The same checks are in the engines test suite
(`test-pscl.R`, `test-continuous.R`). actual.json `pass` covers every criterion of expected.json.

| k | run | reference and tolerance | result |
|---|---|---|---|
| 1 | adapter vs an independent base-R implementation, binary, 18 configurations | `pscl_reference()` with psrwe's overlaps, 1e-12; overlap by own integration, 1e-3 | passed: 1.1e-16; overlap 7.6e-4 |
| 2 | A = 0 is the post-stratified current-only analysis | by hand, 1e-14; unchanged when external outcomes are flipped | passed: difference 0 |
| 3 | one stratum is the pooled composite likelihood | closed form, 1e-14 | passed: difference 0 |
| 4 | OC, 5 scenarios × null / alternative × A, 1,000 replicates | known truth; bias within 3 MC SE in the 24 no-drift cells | passed: max \|z\| 1.79; drift cells reported |
| 5 | adapter vs independent implementation, continuous | `pscl_reference()`, 1e-12; A = 0 by hand | passed: 7.1e-15 |
| 6 | psrwe's other SE methods (sjk, cjk, sbs, cbs) | independent computations, 1e-12 / 1e-10 | passed: 5.1e-15; cbs should not be offered as it is |
| 7 | supplementary OC: sample size, strata, inverse_distance, wrong PS model, continuous poor overlap | the original cell reproduced; all 41 cells run | passed (2/2); Wald anti-conservative with 25 controls or 10 strata; inverse_distance NaN SEs under poor overlap |
