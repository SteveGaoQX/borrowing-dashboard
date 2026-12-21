# A4 Commensurate prior — hyperparameters

**DRAFT — not yet reviewed** (round-1 agent, 2026-10-19)

## Survival prototype (development mode)

Historical interval log hazards have independent Normal(log(0.1), 2²) priors in the supplied time unit; these provisional values require review for the time scale and clinical setting. Current-control log hazards are Normal(historical log hazard, 1 / tau), with one shared precision tau ~ Gamma(2, 2), shape/rate. The plan's `log_hr_prior` supplies the Normal prior for the single proportional-hazards treatment log hazard ratio; absent that, the survival helper defaults to Normal(0, 10²). These priors are not calibrated to a published trial and prior sensitivity remains to be assessed. `tau_fixed > 0` fixes tau for reference checks; zero estimates tau. Default MCMC uses 4 chains, 1000 warmup and adapt_delta 0.95; total iterations per chain are 1000 plus the requested number of draws divided across chains (rounded up). Historical studies are pooled. The model is exposed as COMMENSURATE_SURV in development mode and remains validation-pending.

## Platform engine (psborrow2 wrapper, register `COMMENSURATE` 2.0 params_schema)

| hyperparameter | meaning | default | how to choose | when to change |
|---|---|---|---|---|
| `tau_prior` = Gamma(shape, rate) | prior on the commensurability **precision** τ (α_c ~ N(α_ext, 1/τ)); the most important setting | Gamma(0.001, 0.001) | Prespecify. Gamma(0.001, 0.001) is not vague: it puts its mass at very small and very large τ, so it tends to borrow almost nothing or almost everything. Compare it with Gamma(1, x) (a smaller x borrows more); elicit via the implied prior on the gap α_c − α_ext and check type I error / power under drift | Always show the sensitivity; change when operating characteristics under conflict are unacceptable |
| `baseline_prior` = N(mean, sd) | prior on the external control intercept α_ext (log-odds) | N(0, 10) | Weakly informative on the logit scale; sd 10 is very flat (sd 2.5 is a common alternative) | If the external cohort is tiny or has 0 / n events |
| `trt_prior` = N(mean, sd) | prior on the treatment coefficient β (log-OR conditional on the covariates; not borrowed); mean and sd both used | N(0, 10) | Weakly informative | Rarely; sensitivity only |
| `covariate_prior_scale` | prior sd of each covariate slope per sd of that covariate: slope_k ~ N(0, (scale / sd_k)²) per unit, sd_k over the records used | 10 (log-odds per covariate sd) | Wide by default; psborrow2 itself has no default for covariate priors | A smaller value pulls the covariate adjustment toward none |
| `adjust` | true: fit the participant-level covariates when the dataset has records; false: fit the summary data without covariates | true | — | To compare with and without covariate adjustment |
| `engine` | psborrow2 (the analysis engine) or rstan (in-house reference for tests and benchmarks: summary data, no covariates, treatment prior centred at 0) | psborrow2 | — | Tests and benchmarks only |
| `tau_fixed`, `drop_external` | reference engine only: a positive `tau_fixed` holds τ fixed; `drop_external` drops the external likelihood (the no-borrowing end in benchmarks); given with the default engine, the run uses the reference engine (binary rstan, continuous quadrature) and the result notes it | absent | Degenerate checks (τ = 1e6 → pooling, 1e-6 → no borrowing) | Validation runs, benchmarks |
| `mcmc` chains / iter / warmup / adapt_delta / max_treedepth | sampler settings (iter counts warmup) | 4 / 3000 / 1000 / 0.99 / 12 (adapt_delta 0.95 on the rstan references) | Increase iter if bulk ESS is low; with the default Gamma(0.001, 0.001) tau prior some divergences remain at 0.99 and are reported as warnings | Divergences, R-hat > 1.01 |

Continuous endpoint (`params_schema_by_endpoint.continuous`): the same parameters in outcome units, σ_ref the
current-control sd. Defaults: `tau_prior` Gamma(0.001, 0.001 σ_ref²) (the binary default applied to τ σ_ref², so the
borrowing does not depend on the outcome's units), `baseline_prior` = the plan's control vague prior, `trt_prior`
N(0, (100 σ_ref)²), `covariate_prior_scale` 100 (slope prior sd per covariate sd, in current-control sds:
slope_k ~ N(0, (100 σ_ref / sd_k)²)), and `sd_prior` = half-Cauchy(σ_ref, 5 σ_ref) on the one outcome sd of all
patients (psborrow2's form: a Cauchy density restricted to sd > 0; psborrow2 itself has no default). The fit runs on y / σ_ref with
these priors rescaled (6 significant digits), so with the defaults they are fixed numbers (Gamma(0.001, 0.001),
N(0, 100²), half-Cauchy(1, 5), slopes N(0, 100²) per covariate sd) and one compiled program serves datasets with
different sds. The engine is left
out of a continuous plan to run psborrow2; `quadrature` (τ integrated numerically, exact otherwise) and `rstan` are the
in-house references with the arm sds known, the only engines that take `tau_fixed`.

## psBayesborrow `commensurate.bin` (used in the smoke test only — a different definition)

| argument | meaning | default | smoke-test setting |
|---|---|---|---|
| `method.borrow` | list of `list(prior = "noborrow" / "fullborrow" / "normal" / "cauchy", scale = s)` | none (required) | noborrow, fullborrow, normal 0.5, cauchy 0.5 |
| `scale` | scale of the half-normal / half-Cauchy prior on τ, where τ is the **SD** of `gammaCC − gammaEC` | none | 0.5 |
| `chains`, `iter`, `warmup`, `thin` | rstan sampler settings | 2, 4000, iter/2, 1 | 2, 2000, 1000, 1 |
| `alternative`, `sig.level` | one-sided test on the log-OR: reject if P(log-OR > 0) > 1 − sig.level | "greater", 0.025 | same |
| `seed` | rstan seed | random | 20261019 |
| formula | outcome ~ covariates (≥ 1 covariate required) | — | `y ~ x`, balanced dummy x with MLE coefficient 0 |

No priors on the log-OR `theta`, the external log-odds `gammaEC` or covariate coefficients `beta` (flat); no
`adapt_delta` control.

## hdbayes `glm.commensurate` (Rockfish; alignment run T3-1)

`beta0.mean` 0, `beta0.sd` 10 (prior on historical coefficients); `p.spike` 0.1, `spike.mean` 200, `spike.sd` 0.1,
`slab.mean` 0, `slab.sd` 5 (spike-and-slab of half-normals on each precision τ_j); `disp.mean` 0, `disp.sd` 10;
`iter_warmup` / `iter_sampling` / `chains` 1000 / 1000 / 4. For the alignment run set `p.spike = 0` so τ has a single
half-normal prior and match it to psborrow2's `prior_half_normal`.

## Settings used in the smoke test

Pooled external controls 60/230; current control 13/30, treatment 18/30; `y ~ x` with a balanced dummy covariate;
method.borrow = noborrow, fullborrow, HalfNormal(0, 0.5), HalfCauchy(0, 0.5) on the SD τ; 2 chains × 2000 iterations,
1000 warmup, thin 1, seed 20261019; alternative "greater", sig.level 0.025.
