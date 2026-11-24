# B6 runs/1: psBayesborrow against psborrow2, same data and same commensurate model

Status (2026-11-23, Sijia): **passed for continuous and survival (both priors); binary passed on a repeat with fresh
seeds and missed 2 MCSE narrowly on the first seeds (z 2.05 / 2.36 at the strong-borrowing prior), which we trace
to psBayesborrow understating its own Monte Carlo error (see below).** The two programs agree to within 0.007 on
every posterior mean, against posterior SDs of 0.16–0.39. Run in the container (CmdStan 2.36.0), not on Cannon.

## Why reweighting

Both packages fit the same model for each endpoint: linear predictor γ_source + θ·treat + β'x with β shared across
sources and γ_current ~ Normal(γ_external, σ); flat priors elsewhere (psborrow2: Normal(0, sd 1000), outcome SD
half-normal(0, 1000), Weibull shape exponential(rate 0.001)). Binary is logistic, continuous normal, survival Weibull
PH (psBayesborrow writes it as weibull(shape, exp(−lp/shape)), the same density as psborrow2's). They differ only in
where the borrowing prior sits: psBayesborrow on the SD σ (half-normal or half-Cauchy only), psborrow2 on the
precision 1/σ² (gamma, half-normal, ...). No prior in one family equals one in the other, so the psBayesborrow draws
(σ ~ half-Cauchy(1)) are importance-reweighted to the prior that psborrow2 uses, precision ~ Gamma(0.5, b), i.e.
p(σ) ∝ σ⁻² exp(−b/σ²). The weight σ⁻² exp(−b/σ²)(1 + σ²) is bounded, so the reweighted estimates are stable (Kish ESS
6,700–31,000 of 40,000 draws). Two settings: b = 0.125 (σ mode 0.35, strong borrowing) and b = 2 (σ mode 1.41, weak
borrowing). Data: the same 200 patients as runs/2.

## Result (actual.json): treatment effect θ, mean / SD (Monte Carlo SE in brackets)

| endpoint | precision prior | psBayesborrow (reweighted) | psborrow2 | z mean | z SD |
|---|---|---|---|---|---|
| binary (log-OR) | Gamma(0.5, 0.125) | 0.4691 (0.0022) / 0.3762 (0.0021) | 0.4623 (0.0025) / 0.3828 (0.0019) | **2.05** | **2.36** |
| binary | Gamma(0.5, 2) | 0.3738 (0.0042) / 0.3905 (0.0033) | 0.3682 (0.0023) / 0.3890 (0.0019) | 1.16 | 0.39 |
| binary, seeds + 1000 | Gamma(0.5, 0.125) | 0.4617 (0.0023) / 0.3780 (0.0021) | 0.4587 (0.0023) / 0.3789 (0.0019) | 0.92 | 0.32 |
| binary, seeds + 1000 | Gamma(0.5, 2) | 0.3713 (0.0043) / 0.3863 (0.0029) | 0.3664 (0.0024) / 0.3931 (0.0019) | 0.99 | 1.97 |
| continuous (mean diff.) | Gamma(0.5, 0.125) | 0.4380 (0.0013) / 0.1651 (0.0011) | 0.4384 (0.0010) / 0.1642 (0.0008) | 0.24 | 0.68 |
| continuous | Gamma(0.5, 2) | 0.4415 (0.0027) / 0.1706 (0.0016) | 0.4384 (0.0010) / 0.1693 (0.0008) | 1.08 | 0.70 |
| survival (log-HR) | Gamma(0.5, 0.125) | −0.5543 (0.0014) / 0.2046 (0.0012) | −0.5571 (0.0010) / 0.2049 (0.0011) | 1.60 | 0.18 |
| survival | Gamma(0.5, 2) | −0.5628 (0.0033) / 0.2111 (0.0020) | −0.5686 (0.0011) / 0.2104 (0.0011) | 1.70 | 0.30 |

psborrow2: no divergent transitions in any fit, R-hat ≤ 1.0002, bulk ESS ≥ 24,000. psBayesborrow: divergent
transitions in 1,035–2,046 of 40,000 draws (2.6–5.1 %): binary 1,344 and 1,035 (two seed sets), continuous 2,046,
survival 1,692.

## The binary miss

On the first seeds the binary strong-borrowing comparison is 2.05 (mean) and 2.36 (SD) combined MCSE apart. Repeating
it with every Stan seed shifted by 1000 gives 0.92 and 0.32. The two psBayesborrow runs differ from each other by
0.0074, i.e. 2.36 of their own combined batch-means MCSE, while the two psborrow2 runs differ by 1.1 of theirs. So
psBayesborrow's Monte Carlo error is larger than its batch-means estimate, which is what the divergent transitions
(the centred parametrisation's funnel, runs/3) lead one to expect. The disagreement is 2 % of the posterior SD. We
read it as the same sampler problem as in runs/3 and runs/4, not as a difference between the two models.

An earlier version of this run (commit 420c727, binary only) used a slightly different set of 50 matched external
controls: `psmatch` draws random numbers, and that script generated fewer outcomes before calling it, so 24 of the 50
differed from runs/2. Its result was z 1.75 / 0.77 (b = 0.125) and 1.14 / 0.05 (b = 2). This version uses the runs/2
generator unchanged, so runs/1, 2 and 3 share the same 200 patients.

## Rerun

```
cd codebase/methods/B6_ps_commensurate/runs/1
Rscript run.R all .          # about 20 minutes; rstan, psBayesborrow 1.1.0, psborrow2 0.0.5.1, CmdStan
Rscript run.R binary . 1000  # the repeat with fresh seeds (writes actual_binary_seed+1000.json)
```
(actual.json here was assembled from the per-endpoint runs `run.R binary|continuous|survival .` and the repeat.)
