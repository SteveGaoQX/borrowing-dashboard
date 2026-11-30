# PSCL operating characteristics (TASKS 3.5)

Run 2026-10-17. 1000 replicates per cell; at most 3 failed PSCL fits in a cell (poor overlap only).
Figure: `docs/figures/oc_pscl.png`. Every number: `oc_pscl_summary.csv` (per cell) and `<cell>.oc.json` (with provenance).
Reproduce: `.venv/bin/python scripts/run_oc_pscl.py 1000 11 8 && .venv/bin/python scripts/oc_pscl_figure.py`
(about 10 minutes on 8 cores).

## Design

- Current trial: 100 treated, 50 controls. External controls: 300. Four covariates (2 normal, 2 binary). The outcome is
  logistic in the covariates. Generator: `dynborrow.sim.participants`, the same one used for the example datasets.
- Truth: marginal response rates over the current-trial covariate distribution, computed by quadrature.
  p_control = 0.391. Under the alternative (logit effect 0.7) the true risk difference is 0.153.
- PSCL: 5 PS strata, allocation proportional to the overlap coefficient, jackknife SE, Wald interval.
  total_borrow ∈ {0, 25, 50, 100}. Decision rule: reject when the lower 97.5% one-sided Wald bound of the RD exceeds 0.
- Anchors, fitted on the same replicates from aggregate counts: NO_BORROW and FULL_POOL with Beta(1,1) priors.
  Their rule is P(RD > 0) > 0.975.
- Monte Carlo SE: about 0.006 for a rejection rate near 0.03, about 0.015 for power near 0.5, about 0.007 for coverage near 0.95.

| scenario | external population | true external control rate |
|---|---|---|
| balanced | same covariate distribution and outcome model | 0.391 |
| imbalanced | covariates shifted 0.5 SD; same outcome model | 0.434 |
| poor_overlap | covariates shifted 1.5 SD, spread ×0.6; same outcome model | 0.517 |
| imbalanced_drift | as imbalanced, plus +0.6 logit drift no covariate explains | 0.566 |
| imbalanced_drift_neg | as imbalanced, plus −0.6 logit drift (external controls worse) | 0.310 |

## Type I error (true RD = 0; nominal one-sided 0.025)

| scenario | NO_BORROW | PSCL A=0 | A=25 | A=50 | A=100 | FULL_POOL |
|---|---|---|---|---|---|---|
| balanced | 0.027 | 0.043 | 0.035 | 0.035 | 0.029 | 0.029 |
| imbalanced | 0.032 | 0.043 | 0.035 | 0.030 | 0.025 | 0.006 |
| poor_overlap | 0.020 | 0.035 | 0.036 | 0.037 | 0.037 | 0.001 |
| imbalanced_drift | 0.019 | 0.033 | 0.002 | 0.000 | 0.000 | 0.000 |
| imbalanced_drift_neg | 0.026 | 0.038 | **0.096** | **0.151** | **0.252** | 0.252 |

## Power (true RD = 0.153)

| scenario | NO_BORROW | PSCL A=0 | A=25 | A=50 | A=100 | FULL_POOL |
|---|---|---|---|---|---|---|
| balanced | 0.425 | 0.459 | 0.600 | 0.692 | 0.755 | 0.768 |
| imbalanced | 0.438 | 0.475 | 0.596 | 0.666 | 0.715 | 0.546 |
| poor_overlap | 0.415 | 0.461 | 0.493 | 0.488 | 0.490 | 0.114 |
| imbalanced_drift | 0.441 | 0.486 | 0.362 | 0.296 | 0.203 | 0.026 |
| imbalanced_drift_neg | 0.405 | 0.444 | 0.758 | 0.897 | 0.951 | 0.968 |

## Findings

1. **When the covariates explain the difference, PSCL removes the bias and still gains power.**
   - Under imbalanced, full pooling biases the control rate by +0.037. RD coverage drops to 0.89, and power falls to 0.55
     because the external controls look better than the current ones.
   - PSCL keeps the control-rate bias within ±0.004 at every A. Power rises from 0.48 (A=0) to 0.72 (A=100), and
     RD coverage stays at or above 0.93.
   - Under balanced, PSCL with A=100 essentially reaches full pooling (power 0.755 vs 0.768).

2. **Poor overlap: PSCL degrades gracefully into little borrowing.** About 55% of external controls are trimmed. The
   realised borrowing reaches only 84 of the requested 100, because strata with too few external controls are capped.
   Bias, coverage and type I error stay near the no-borrowing values. The power gain is small (0.46 → 0.49). Full
   pooling, by contrast, has a +0.106 control bias, coverage 0.54 and power 0.11.

3. **An outcome drift that no covariate explains passes straight through PSCL, and its direction decides the harm.**
   - When the external controls are worse (imbalanced_drift_neg), type I error grows with A: 0.096, 0.151, 0.252 at
     A = 25, 50, 100. At A=100 it equals full pooling (0.252), and RD coverage falls to 0.75. The power of 0.95 in this
     scenario is inflated by the same bias; it is not a real gain.
   - When the external controls are better (imbalanced_drift), PSCL becomes conservative instead: type I error goes to
     0 and power falls from 0.49 to 0.20.
   - PS adjustment can even make things slightly worse than pooling. In imbalanced_drift_neg the covariate shift (+0.04
     on the rate) partly offset the drift (about −0.12). PSCL removes the covariate part and keeps the whole drift, so
     its control-rate bias at A=100 (−0.073) exceeds full pooling's (−0.066).
   - **total_borrow is fixed in advance and does not react to conflict.** PSCL needs a sensitivity analysis over A, or a
     prior-data conflict check (for example PS_SAM, TASKS 1.3), before it is used where unmeasured differences are
     plausible.

4. **The Wald interval is slightly anti-conservative with small strata.**
   - At A=0 the type I error is 0.033–0.043 against the nominal 0.025, about 2–3 MC SE above it in balanced and imbalanced.
     RD coverage is 0.93 (MC SE about 0.008). With n_c = 50 and 5 strata there are only about 10 current controls per
     stratum, and the per-stratum binomial Wald variance understates the spread: mean SE / empirical SD = 0.92 under
     balanced at A=0.
   - The unstratified Wald test on the same balanced replicates rejects at 0.033. So part of the excess comes from Wald
     itself, and stratification adds the rest.
   - Borrowing shrinks the problem (type I 0.025–0.029 at A=100 when sources agree). The jackknife SE is close to
     calibrated whenever external controls are borrowed: SE/SD 0.95–1.02.
   - Consequence: report PSCL with total_borrow = 0 only as a sensitivity anchor, not as a validated frequentist test.
     The project's NO_BORROW Bayesian anchor holds 0.020–0.032.

## Limits

- One design point (n_t = 100, n_c = 50, 300 external controls, 5 strata, allocation by overlap). The sample-size,
  number-of-strata, inverse_distance and PS-misspecification variations are run in the supplementary study below.
- The PS model is correctly specified here (main effects, which is how the covariates enter); see the supplementary study.
- The SE ignores the uncertainty from estimating the PS, as psrwe does. The calibration in finding 4 includes that effect.
  psrwe's complex jackknife (`cjk`) carries it; it is validated in codebase/methods/B2_pscl/runs/6 (effect SE 45 % above
  jk on `synthetic_pscl_imbalanced_v1`) but not exposed by the platform.
- NO_BORROW and FULL_POOL are Bayesian and use the aggregate counts. Their rejection rule is a posterior probability, so
  they are reference points, not a like-for-like frequentist comparison.

## Supplementary study (2026-11-27, Sijia): codebase/methods/B2_pscl/runs/7

40 more cells × 1,000 replicates, one change at a time from the design above, plus one cell that repeats
`imbalanced_null` exactly (rejection rates and coverages identical). Details and every number: runs/7/CHECK.md and
oc_summary.csv there.

- **25 current controls**: at A = 0 the Wald test is anti-conservative (type I 0.051–0.056, coverage 0.91–0.92);
  borrowing repairs it (0.024–0.034 at A ≥ 25). **100 controls**: near nominal throughout (0.019–0.031). The
  unmeasured drift −0.6 gives type I 0.23–0.24 at A = 100 at both sizes.
- **10 strata** (5 controls per stratum): type I 0.057–0.058 at A = 0, coverage 0.90, and 0.029–0.041 at A = 100;
  18–35 of 1,000 replicates have a stratum without a treated patient (no estimate). **3 strata**: honest interval
  (0.024–0.038) but a small residual control-rate bias under imbalance (+0.004 at A = 100, 3.7–4.0 MC SE). 5 strata are
  the best of the three.
- **inverse_distance**: a stratum with overlap 0 (fewer than 10 external controls) still gets a share, and with one
  external control there the jackknife SE is NaN: 0 (balanced), 2–5 (imbalanced) and 348–367 (poor overlap) of 1,000
  replicates. Over the finite ones it behaves like distance, but borrows less under poor overlap (33 vs 84 of 100).
- **PS model wrong**: leaving the two binary confounders out leaves a control-rate bias of +0.013 at A = 100 (type I
  0.013, power 0.66 vs 0.72); a quadratic true log-PS fitted with main effects does no harm (bias −0.001).
- **Continuous, poor overlap**: 54–55 % trimmed, 83 of 100 borrowed; type I 0.023–0.036 and coverage 0.94–0.95; under
  the effect a control-mean bias of +0.09 at A = 100 (0.013 SD, 3.0 MC SE); power 0.68 → 0.71.
