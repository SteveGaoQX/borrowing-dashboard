# B6 runs/6: psborrow2's PS-weighting route on the smoke-test data

Result: passed, 8 of 8 checks. The weighted fences are within 0.044 MLE-SE of weighted maximum likelihood, and both
commensurate fits lie between them, for binary and survival.

Setup: the smoke-test data (seed 20261019), analysed the psborrow2 way: no matching, all 300 external controls with weight
PS / (1 − PS) divided by its maximum (mean 0.379, minimum 0.141; Kish ESS 266). PS from a logistic regression of trial
membership on cov1–cov3. 4 chains × 5000, CmdStan 2.36.0.

| endpoint | fit | posterior mean | MLE | / MLE-SE |
|---|---|---|---|---|
| binary (log-OR) | borrowing_none | 0.342 | 0.325 | 0.044 |
| binary | borrowing_full (weighted) | 0.433 | 0.422 | 0.038 |
| survival (log-HR) | borrowing_none | −0.590 | −0.595 | 0.023 |
| survival | borrowing_full | −0.444 | −0.440 | 0.022 |

| endpoint | τ prior | posterior mean (SD) | τ median | divergent / 20,000 |
|---|---|---|---|---|
| binary | Gamma(0.5, 0.125) | 0.367 (0.352) | 4.13 | 0 |
| binary | Gamma(0.001, 0.001) (vignette) | 0.394 (0.320) | 27.7 | 573 |
| survival | Gamma(0.5, 0.125) | −0.534 (0.206) | 4.78 | 0 |
| survival | Gamma(0.001, 0.001) (vignette) | −0.494 (0.189) | 38.1 | 302 |

- The vignette's "vague" Gamma(0.001, 0.001) is not neutral. With these data it goes to large precision, so it borrows
  more than Gamma(0.5, 0.125), and it produces divergent transitions (1.5–2.9 % of draws). In runs/5, where the
  external baseline is far from the trial's, the same prior borrowed little.
- Matching and weighting use the external data differently: binary borrowing_full is 0.643 matched (runs/2) and 0.433
  weighted.

Rerun:
```
cd codebase/methods/B6_ps_commensurate/runs/6
Rscript run.R .           # about 5 minutes
python3 ../verdict.py 6
```
