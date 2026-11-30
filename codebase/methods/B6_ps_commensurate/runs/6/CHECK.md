# B6 runs/6: psborrow2's PS-weighting route on the smoke-test data

Verdict (actual.json `verdict`, `pass`): **passed, 8 of 8 checks (binary and survival).** The weighted fences sit on weighted maximum likelihood
and both commensurate fits lie between them. Run in the container (CmdStan 2.36.0).

## What is run

The smoke-test data (seed 20261019, the runs/2 generator), but in psborrow2's way of using the PS, as in its vignette
(runs/5): no matching; all 300 external controls enter, each with a weight. PS = P(trial | cov1, cov2, cov3) from a
logistic regression on all 450 patients; external weight PS / (1 − PS), divided by its maximum; trial patients weight
1. The external weights have mean 0.379 (minimum 0.141), so the 300 external controls count as about 114 patients;
their Kish effective sample size is 266. psborrow2 multiplies each patient's log-likelihood by the weight.

## Checks and results (actual.json; treatment effect, posterior mean (SD), 4 chains × 5000)

Fences against weighted maximum likelihood (glm / survreg with the same case weights), tolerance 0.1 MLE-SE:

| endpoint | fit | posterior mean | MLE | difference / MLE-SE |
|---|---|---|---|---|
| binary (log-OR) | borrowing_none (trial only) | 0.342 | 0.325 | 0.044 |
| binary | borrowing_full (weighted pooling) | 0.433 | 0.422 | 0.038 |
| survival (log-HR) | borrowing_none | −0.590 | −0.595 | 0.023 |
| survival | borrowing_full | −0.444 | −0.440 | 0.022 |

Hierarchical commensurate prior on the baseline (precision tau):

| endpoint | tau prior | posterior mean (SD) | tau median | divergent of 20,000 | between the fences |
|---|---|---|---|---|---|
| binary | Gamma(0.5, 0.125) | 0.367 (0.352) | 4.13 | 0 | yes |
| binary | Gamma(0.001, 0.001) (vignette) | 0.394 (0.320) | 27.7 | 573 | yes |
| survival | Gamma(0.5, 0.125) | −0.534 (0.206) | 4.78 | 0 | yes |
| survival | Gamma(0.001, 0.001) (vignette) | −0.494 (0.189) | 38.1 | 302 | yes |

Two things to note for the platform:

- The "vague" Gamma(0.001, 0.001) prior on the precision is not neutral: it puts most of its mass on very small and
  very large precisions, and with these data (no outcome drift) the posterior goes to large precision, i.e. strong
  borrowing (tau median 28–38, σ about 0.16–0.19), more than under Gamma(0.5, 0.125). It is also where psborrow2's
  own centred parametrisation produces divergent transitions (1.5–2.9 % of draws). In runs/5 (external baseline far
  from the trial's) the same prior gave small precisions and no divergences.
- Matching (psBayesborrow, 50 of 300 kept) and weighting (psborrow2, all 300 down-weighted) use the external data
  differently, so the two routes' answers are not expected to coincide; on these data the borrowing_full estimates
  are 0.643 (matched, runs/2) and 0.433 (weighted) for binary.

## Rerun

```
cd codebase/methods/B6_ps_commensurate/runs/6
Rscript run.R .      # about 5 minutes; psborrow2 0.0.5.1 and CmdStan
python3 ../verdict.py 6   # checks every rule of expected.json, writes rule_checks, verdict and pass into actual.json
```
