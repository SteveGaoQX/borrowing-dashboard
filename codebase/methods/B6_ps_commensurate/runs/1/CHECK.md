# B6 runs/1: psBayesborrow against psborrow2, same data and same commensurate model

Result: partly passed, 10 of 12 checks. The two packages agree within 2 MCSE for continuous and survival at both
priors and for binary at Gamma(0.5, 2). Binary at Gamma(0.5, 0.125) misses: the means are 2.05 MCSE apart and the SDs
2.36 (limit 2). Every posterior mean agrees within 0.007 (posterior SDs 0.16–0.39).

Why the priors are reweighted: both packages fit the same likelihood (current and external control intercepts linked
by γ_current ~ N(γ_external, σ), covariate coefficients shared, flat priors elsewhere), but psBayesborrow puts its prior
on the SD σ (half-normal or half-Cauchy only) and psborrow2 on the precision 1/σ². No prior is in both families, so
the psBayesborrow draws (σ ~ half-Cauchy(1)) are importance-reweighted to precision ~ Gamma(0.5, b). The weight is
bounded and the Kish ESS is 6,700–31,000 of 40,000 draws. b = 0.125 is strong borrowing (σ mode 0.35), b = 2 weak
(σ mode 1.41). Data: the 200 patients of runs/2.

Treatment effect θ, mean / SD (MCSE in brackets):

| endpoint | precision prior | psBayesborrow (reweighted) | psborrow2 | z mean | z SD |
|---|---|---|---|---|---|
| binary (log-OR) | Gamma(0.5, 0.125) | 0.4691 (0.0022) / 0.3762 (0.0021) | 0.4623 (0.0025) / 0.3828 (0.0019) | 2.05 ✗ | 2.36 ✗ |
| binary | Gamma(0.5, 2) | 0.3738 (0.0042) / 0.3905 (0.0033) | 0.3682 (0.0023) / 0.3890 (0.0019) | 1.16 | 0.39 |
| continuous | Gamma(0.5, 0.125) | 0.4380 (0.0013) / 0.1651 (0.0011) | 0.4384 (0.0010) / 0.1642 (0.0008) | 0.24 | 0.68 |
| continuous | Gamma(0.5, 2) | 0.4415 (0.0027) / 0.1706 (0.0016) | 0.4384 (0.0010) / 0.1693 (0.0008) | 1.08 | 0.70 |
| survival (log-HR) | Gamma(0.5, 0.125) | −0.5543 (0.0014) / 0.2046 (0.0012) | −0.5571 (0.0010) / 0.2049 (0.0011) | 1.60 | 0.18 |
| survival | Gamma(0.5, 2) | −0.5628 (0.0033) / 0.2111 (0.0020) | −0.5686 (0.0011) / 0.2104 (0.0011) | 1.70 | 0.30 |

The binary miss is most likely psBayesborrow's Monte Carlo error being understated. With every Stan seed + 1000 the
same comparison gives z 0.92 / 0.32 (b = 0.125) and 0.99 / 1.97 (b = 2), and psBayesborrow's two runs differ from each
other by 2.36 of its own MCSE, against 1.1 for psborrow2. The repeat is reported in actual.json, not counted.
psborrow2 had no divergent transitions (R-hat ≤ 1.0002, bulk ESS ≥ 24,000); psBayesborrow had 2.6–5.1 % divergent
draws in every fit.

Rerun:
```
cd codebase/methods/B6_ps_commensurate/runs/1
Rscript run.R all .          # about 6 minutes; rstan, psBayesborrow 1.1.0, psborrow2 0.0.5.1, CmdStan
Rscript run.R binary . 1000  # the repeat with Stan seeds + 1000
python3 ../verdict.py 1      # rule_checks, verdict and pass
```
The 50 external controls are read from `matched_external_ids.json` (`../cohort.R`).
