# B6 runs/5: PS-weighting route of psborrow2 against its vignette

Status (2026-11-23, Sijia): **passed: all 99 printed numbers of the vignette reproduced to the last printed digit.**

actual.json: `pass` true, 99/99 numbers.

## What is checked

psborrow2's own worked example of PS-weighted dynamic borrowing, the vignette "2. Matching and Weighting Application
with Dynamic Borrowing" (`match_weight_02_application`, psborrow2 0.0.5.1, dated 2026-05-12): a time-to-event trial
(422 treated, 178 controls) plus 500 external controls, IPTW (ATT) weights as subject weights on the external
controls, hierarchical commensurate prior on the baseline (precision tau ~ Gamma(0.001, 0.001)), exponential and
Weibull-PH outcome models, 3 chains × 10,000 draws, seed 123. `run.R` repeats the vignette's code; `compare.py`
compares every number the vignette prints in its two `summary()` tables and two 95 % interval tables (mean, median,
SD, MAD, 5 % / 95 % / 2.5 % / 97.5 % quantiles and bulk ESS of the treatment log-HR, both baseline log hazards, tau,
the Weibull shape and the HR) against our run.

The data file is not in the CRAN tarball; it is taken from the psborrow2 GitHub repository (see input.json, sha256
recorded) and stored here.

## Result (actual.json)

99 of 99 numbers within half a unit of the last printed digit; the bulk ESS values are identical (e.g. 13767 for the
exponential treatment effect), i.e. CmdStan 2.36.0 with seed 123 reproduces the vignette's draws exactly.

| model | treatment log-HR mean (SD) | HR mean | 95 % interval of HR | tau median | divergent |
|---|---|---|---|---|---|
| exponential | -0.358 (0.109) | 0.704 | 0.565 – 0.865 | 0.051 | 0 |
| Weibull PH | -0.300 (0.110) | 0.745 | 0.599 – 0.922 | 0.075 | 0 |

Note for B6: psborrow2 enters the PS step as a weight on each external control's likelihood (a power-prior-like
discount) and links the baseline only, with tau a precision. Its commensurate step is also written in the centred form,
but here (vague Gamma prior, tau mostly small, i.e. little borrowing) the fits have no divergent transitions.

## Rerun

```
cd codebase/methods/B6_ps_commensurate/runs/5
Rscript run.R .        # about 2 minutes (CmdStan); writes actual_raw.json
python3 compare.py     # writes actual.json, exits 1 on any mismatch
```
