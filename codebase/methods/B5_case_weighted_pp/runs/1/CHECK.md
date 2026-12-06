# B5 runs/1: cwpp() against the authors' script

Result: passed, 24 of 24 checks. With `censoring = "authors"`, `cwpp()` gives the authors' case weights exactly
(difference 0) and the HR, lower and upper of all 8 weightings to the last bit (largest difference 0), on 12 cases:
the authors' cells 4, 18, 21, 30, 46, 64 (X3 patterns 0–2, low and high censoring, β3 from −log 3 to log 3, H0 and
H1), 88 and 130 (treatment delayed 50 and 100 days), 172 and 214 (200 and 50 external controls), and cells 18 and 64
again with idx_n = 2, idx_a0_n = 3.

The authors' 02-full-sims.R runs as published in its own R process (`authors_cell.R`, as in smoke_test.R); `cwpp()`
then starts from the same seed and data set and takes the same random draws in the same order.

Rerun: `cd codebase/methods/B5_case_weighted_pp/runs/1 && Rscript run.R` (about a minute)
