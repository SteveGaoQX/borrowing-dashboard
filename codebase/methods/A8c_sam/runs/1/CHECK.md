# A8c exponential SAM: mathematical validation

Result: **passed**, 2026-11-29, Steve's Windows checkout.
R 4.5.2, SAMprior 3.0.0, RBesT 1.12.0, testthat 3.3.2.
Six test groups passed **413 assertions**, including **384 recorded numerical
comparisons**, with zero failed comparisons, errors or skips. Eleven end-to-end
scenarios cover agreement, conflict in both directions, censoring, zero current
events, hazard-boundary alternatives, high information and nondefault priors.
Previously completed regression checks pass: all 61 existing binary/continuous SAM
expectations and all 216 expectations in the existing core survival test file.
Those engines and test files are unchanged.

From the repository root, with the required R packages already installed:

```sh
Rscript --vanilla codebase/methods/A8c_sam/run_survival_validation.R
```

Actual PowerShell command on the recorded Windows machine:

```powershell
& 'D:\R-4.5.2\bin\Rscript.exe' --vanilla 'codebase/methods/A8c_sam/run_survival_validation.R'
```

The runner never installs packages. It executes the existing testthat harness
with the single-file filter `^sam-survival$`, refuses skipped/failed test groups,
and saves evidence only after all six groups pass.

| Quantity | Independent reference | Acceptance criterion |
|---|---|---|
| Event count, exposure, censored likelihood | Hand-counted participants, resulting posterior shapes/rates and individual exponential contributions | Exact shapes/rates for hand-counted fixture; likelihood absolute error <= 1e-12 |
| SAM LRT weight | Raw log likelihood at the historical estimate and its two hazard alternatives | Absolute error <= 1e-10; regular cases also match SAMprior |
| Posterior Gamma components and weights | Conjugacy, including normalized component marginal likelihoods | Absolute error <= 1e-10, or 1e-9 for end-to-end parameter arrays |
| Posterior weights and moments | Adaptive integration of raw likelihood times normalized Gamma prior | Absolute error <= 1e-8 |
| Posterior CDF | Gamma mixture CDF versus direct density integration | Absolute error <= 1e-8 |
| Posterior sampler | Exact mixture mean, variance, fourth moment and CDF | Six analytic MCSE; 60,000 draws, declared seeds |
| Treatment-benefit probability | Exact Beta-CDF identity; regular cases also integrate F_t(lambda) f_c(lambda) | Quadrature absolute error <= 1e-8; sampled probability within 6 sqrt(p(1-p)/10000) + 1/10000 |
| Invariances | Same sufficient statistics, treatment/control separation, consistent time-unit conversion | Declared absolute tolerances in the comparison CSV |

All Gamma parameters are shape/rate. For control posterior weights `v_j` and
components `Gamma(a_cj,b_cj)`, and treatment `Gamma(a_t,b_t)`, the exact probability is

`sum_j v_j * pbeta(b_t/(b_t+b_cj), a_t, a_cj)`.

Posterior inference conditions on the fitted SAM weight. The probability is
computed in the benefit direction `lambda_t < lambda_c`. The decision uses the
returned sampled probability and cutoff 0.95; comparison with an exact-reference
decision is required only when the exact probability is more than the declared
Monte Carlo tolerance away from that cutoff.

## Material source repairs reproduced on the same inputs

| Case | Original project copy | Repaired engine | Independent reference |
|---|---|---|---|
| High-information LRT, delta = 1e-5 | Fails: package weight is nonfinite | Weight 0.401318346020604 | Weight 0.401318346020623 |
| Zero events in both current arms; seed 123, 10,000 draws | Benefit probability 0.3751 | Benefit probability 0.4927 | Exact probability 0.500001024875328 |

The original implementation is read from Git revision `edf404e` during the run;
the repaired implementation is the directly patched
[project script](../../../../own_projects/RWD_survival/R/func/SAM_survival.R).
The engine patch is 32 added and 13 removed lines, including comments, with its
original public arguments, return fields, priors and cutoff preserved.

The first problem is underflow in SAMprior's Gamma-density ratio. The second is
underflow of tiny Gamma draws to zero, producing false ties. Log calculations
repair both without changing the exponential SAM model. Exact zero mixture
weights are also checked. Fifteen assertions specific to the removed refactor's
extra API/guards were removed; all 384 independent numerical comparisons remain.
See [source provenance and all repairs](../../code/SOURCE.md).

## Files and scope

- [input.json](input.json): fixed scenario summaries, deterministic record-generation rule and hand-counted records.
- [params.json](params.json): priors, margins, seeds, draws, cutoff and tolerance definitions.
- [expected.json](expected.json): independent reference values, tolerances and reference type for every comparison.
- [actual.json](actual.json): results, posterior parameters, versions and original-versus-repaired evidence, including the baseline Git blob.
- [comparisons.csv](comparisons.csv): actual, expected, absolute difference, tolerance and pass/fail for every numerical comparison.
- [sessionInfo.txt](sessionInfo.txt): R platform and loaded package versions.

This is validation of the standalone **exponential survival engine's mathematical
correctness**, including censored records. It establishes neither type I error
control nor reproduction of supplementary Table S4. Numerical integration uses
regular Gamma fixtures; near-singular zero-event cases use exact Gamma/Beta
references. Positive historical events are required by `Gamma(D_h,T_h)`.
The original input-handling assumptions are retained: well-formed arm indicators,
proper priors and positive exposures. PWE, Weibull and dashboard registration
remain outside this run.
