# B6 runs/5: psborrow2's PS-weighting vignette

Result: passed, 99 of 99 checks. Every number printed in the vignette is reproduced to its last digit, and the bulk
ESS values are identical (13767 for the exponential treatment effect), so CmdStan 2.36.0 with seed 123 gives the
vignette's draws exactly.

The vignette is "Matching and Weighting Application with Dynamic Borrowing" (`match_weight_02_application`,
psborrow2 0.0.5.1): 422 treated, 178 controls and 500 external controls, IPTW (ATT) weights on the external controls,
hierarchical commensurate prior on the baseline with precision τ ~ Gamma(0.001, 0.001), exponential and Weibull PH
models, 3 chains × 10,000, seed 123. `compare.py` checks every number of its two `summary()` tables and two 95 %
interval tables. The data file is not in the CRAN tarball; it comes from the psborrow2 GitHub repository (sha256 in
input.json).

| model | log-HR mean (SD) | HR mean | 95 % interval of HR | τ median | divergent |
|---|---|---|---|---|---|
| exponential | −0.358 (0.109) | 0.704 | 0.565 – 0.865 | 0.051 | 0 |
| Weibull PH | −0.300 (0.110) | 0.745 | 0.599 – 0.922 | 0.075 | 0 |

Rerun:
```
cd codebase/methods/B6_ps_commensurate/runs/5
Rscript run.R .        # about 2 minutes; writes actual_raw.json
python3 compare.py     # writes actual.json
```
