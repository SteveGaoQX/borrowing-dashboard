# B8 runs/5: the warning of every BART fit, its source and its effect

Status (2026-11-29, Sijia): **passed**, 15 of 15 checks. The warning "subscript out of bounds
(index 0 >= vector size 0)" comes from one line of borrowr's compiled sampler and changes no result.

## Source

`src/cwbart.cpp` line 82, `double *ixp = &xpv[0];`, takes the address of element 0 of the test-set vector.
`borrowr` calls `wbart()` without a test set, so the vector is empty and Rcpp's bounds check warns. The pointer is used
only to predict at test rows (line 373), which never happens with zero test rows.

## What is checked

Data and settings: the smoke-test data-generating process (primary, one exchangeable and one shifted controls-only
source), fixed seeds.

1. **One `wbart()` fit without a test set:** exactly this one warning. The same fit with a one-row test set: no warning.
2. **Training output of those two fits, same seed:** bit-identical fitted values, σ draws, variable counts and trees.
3. **`pate(estimator = "BART")`:** 6 warnings, one per BART fit, all this message.
4. **`pate()` again, with borrowr's `wbart()` replaced by a wrapper that adds a one-row test set:** no warning, and the
   PATE draws, MEM log likelihoods and probabilities, EY0 and EY1 are bit-identical.

## Result (actual.json)

All 15 checks pass. Every comparison is exact.

## Rerun

```
cd codebase/methods/B8_mem_bart/runs/5 && Rscript run.R      # about 15 s
```
