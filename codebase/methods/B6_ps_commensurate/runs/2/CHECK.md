# B6 runs/2: fences (noborrow / fullborrow against maximum likelihood)

Verdict (actual.json `verdict`, `pass`): **passed, 6 of 6 checks** (three endpoints × noborrow / fullborrow).

## What is checked

psBayesborrow's `noborrow` and `fullborrow` models put flat priors on every parameter, so their posterior mean of the
treatment effect must sit on the maximum-likelihood estimate of the same model, up to the skewness of the likelihood:
current trial only for `noborrow`, current + PS-matched external controls pooled for `fullborrow`. The MLE comes from
base R (`glm(binomial)`, `lm`, `survreg(dist = "weibull")` converted to a PH log-HR), an implementation independent of
the package's Stan programs. Tolerance: 0.1 MLE-SE (the smoke test had used 0.5 with 2 × 600 draws).

## Result (actual.json; 4 chains × 5000 iterations, 10,000 draws)

| endpoint | model | posterior mean | MLE | difference / MLE-SE |
|---|---|---|---|---|
| binary (log-OR) | noborrow | 0.339 | 0.325 | 0.037 |
| binary | fullborrow | 0.643 | 0.625 | 0.055 |
| continuous (mean diff.) | noborrow | 0.442 | 0.447 | 0.032 |
| continuous | fullborrow | 0.438 | 0.435 | 0.026 |
| survival (log-HR) | noborrow | -0.592 | -0.595 | 0.015 |
| survival | fullborrow | -0.504 | -0.499 | 0.033 |

All six within 0.1 MLE-SE. The two fence models sample cleanly: no divergent transitions, R-hat ≤ 1.001, effective
sample size above 6,000 for the treatment effect.

## Rerun

```
cd codebase/methods/B6_ps_commensurate/runs/2
Rscript run.R 4 5000 .      # about 10 min on one core; also produces the runs/3 numbers
python3 ../verdict.py 2     # checks every rule of expected.json, writes rule_checks, verdict and pass into actual.json
```

The cohort is that of runs/1 (`../cohort.R`, `../1/matched_external_ids.json`).
