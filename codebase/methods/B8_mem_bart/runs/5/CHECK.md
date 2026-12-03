# B8 runs/5: the warning of every BART fit

Result: passed, 15 of 15 checks. The warning "subscript out of bounds (index 0 >= vector size 0)" comes from one line
of borrowr's compiled sampler and changes no result.

Source: `src/cwbart.cpp` line 82, `double *ixp = &xpv[0];` takes the address of element 0 of the test-set vector.
borrowr calls `wbart()` without a test set, so the vector is empty and Rcpp warns. The pointer is only used to predict
at test rows (line 373), and there are none.

Checks (smoke-test DGP, fixed seeds):
1. One `wbart()` fit without a test set gives exactly this warning; with a one-row test set, none.
2. The training output of those two fits (fitted values, σ draws, variable counts, trees) is bit-identical.
3. `pate(estimator = "BART")` gives 6 warnings, one per BART fit.
4. `pate()` with `wbart()` wrapped to add a one-row test set: no warning, and the PATE draws, MEM log likelihoods,
   probabilities, EY0 and EY1 are bit-identical.

Rerun: `cd codebase/methods/B8_mem_bart/runs/5 && Rscript run.R` (about 15 s)

In `actual.json`, a compared vector longer than 20 values is stored as its length, first 5 values, mean and the md5 of
its full-precision text (`shrink_vec()` in run.R); both sides of every such check have the same md5.
