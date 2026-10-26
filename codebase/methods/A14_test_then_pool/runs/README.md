# A14 Test-then-pool — proposed validated reproducible runs (task 4)

Each run gets `runs/<k>/` with input.json, params.json, seed, expected.json, actual.json, CHECK.md. None is saved here yet.

1. **exists:** `engines/tests/testthat/test-test-then-pool.R` — Wilson interval = `prop.test(correct = FALSE)` (1e-10);
   Newcombe method 10 on the published example 56/70 vs 48/80 → (0.0524, 0.3339) within 5e-4; pooled estimate
   (x_c + Σx_h)/(n_c + Σn_h) under agreement and x_c/n_c under conflict; α_test = 0 / 1 limits. Re-run 2026-10-19: 24
   expectations pass. TODO: copy into `runs/1/`.
2. **checked in the smoke test, TODO save:** Viele et al. 2014 §2.3 — historical 65/100, current control n = 200, size 0.10:
   paper pools for 109–149 responses. Engine with `test = "fisher"` gives 109–149 (exact match); default `"chisq"` gives
   111–148. Reference: paper text; tolerance: exact integer boundaries.
3. **TODO:** Viele et al. 2014 Figure 4 (expected borrowed subjects, type I error, power vs true control rate for sizes
   0.20/0.10/0.05/0.01; historical 65/100, n = 200 per arm, final Fisher test at 0.025). Reference: exact enumeration over
   Bin(200, p_c) × Bin(200, p_t) written independently of the engine; check against the figure's text anchors. Anchor
   computed 2026-10-19: at true p_c = 0.75, size 0.10, expected borrowed subjects = 46.2 with the Fisher region and 39.8 with
   the uncorrected chi-square region; the paper says "around 40" (read off a figure — too coarse to discriminate).
4. **TODO:** degenerate limits on random inputs: α_test = 0 equals the pooled analysis and α_test = 1 the separate
   analysis exactly (closed form), fixed seed for the input grid.
5. **TODO (after reading Li et al. 2020):** continuous test-then-pool against that paper's table.
