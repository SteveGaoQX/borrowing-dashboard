# B6 runs/2: noborrow / fullborrow against maximum likelihood

Result: passed, 6 of 6 checks. With flat priors the posterior mean of the treatment effect is within 0.1 MLE-SE of
the MLE of the same model for all three endpoints (largest 0.055).

The MLE is from base R, independent of the package's Stan code: `glm(binomial)`, `lm`, `survreg(weibull)` converted to
a PH log-HR, with treat + cov1–cov3. noborrow uses the current trial only; fullborrow pools in the 50 PS-matched
external controls. 4 chains × 5000.

| endpoint | model | posterior mean | MLE | difference / MLE-SE |
|---|---|---|---|---|
| binary (log-OR) | noborrow | 0.339 | 0.325 | 0.037 |
| binary | fullborrow | 0.643 | 0.625 | 0.055 |
| continuous | noborrow | 0.442 | 0.447 | 0.032 |
| continuous | fullborrow | 0.438 | 0.435 | 0.026 |
| survival (log-HR) | noborrow | −0.592 | −0.595 | 0.015 |
| survival | fullborrow | −0.504 | −0.499 | 0.033 |

No divergent transitions, R-hat ≤ 1.001, ESS above 6,000.

Rerun:
```
cd codebase/methods/B6_ps_commensurate/runs/2
Rscript run.R 4 5000 .      # about 10 minutes; also the runs/3 fits
python3 ../verdict.py 2
```
