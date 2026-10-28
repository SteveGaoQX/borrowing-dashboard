# Evaluation report (living document)

Four layers, kept apart as the brief asks: numerical correctness, operating characteristics, agent reliability, workflow
value. Every number below points at the artefact that produced it. Updated 2026-10-18.

## 1. Numerical correctness (engines)

Reference implementations sit next to the package engines; each `ready` method has a reference check, degenerate-case checks
and a round trip through the Python gates (`src/dynborrow/register/methods.yaml` → `validation_evidence`; tests in `engines/tests/testthat/`).

| Method | Reference | Agreement | Test file |
|---|---|---|---|
| PP_FIXED | closed form (R) vs scipy (Python); BayesPPD fixed a0 | 1e-10; identical posterior parameters | test-pp-fixed-analytic.R, test-package-engines.R |
| NPP | quadrature oracle (one study) vs BayesPPD / NPP samplers | p_c mean within 0.01, a0 mean within 0.03 | test-npp-quadrature.R, test-package-engines.R |
| RMAP | RBesT vignette (8 ankylosing spondylitis placebo arms) | tau 0.387; ESS 35 / 23 / 82; robust ESS 25; P(RD > 0) 0.9915 | test-reference-runs.R |
| SAM | paper formula w = 1/(1+R); conjugate mixture update | 1e-10 (weight), 1e-8 (posterior) | test-package-engines.R |
| PSCL | independent base-R implementation, 18 cases; kernel-density overlap | 1e-12; overlap within 1e-3 | test-pscl.R (418 assertions) |
| PS_SAM | independent glm / trimming / Kish recomputation (4 datasets x 2 trims); closed-form LRT; direct SAMprior / RBesT calls; RWD_lang's PS_SAM block on its own simulated data; weight 0 = NO_BORROW, weight 1 = PS-weighted prior alone | 1e-10 (prior, posterior), 1e-12 (weight) | test-ps-sam.R (2026-10-27) |
| TEST_THEN_POOL | prop.test; Newcombe's published example 56/70 vs 48/80 | Wilson 1e-10; Newcombe within 5e-4 | test-test-then-pool.R |
| COMMENSURATE | psborrow2 via CmdStan (Rockfish), concordant + conflicting history; fixed-tau limits | p_c, RD means within 0.01; limits equal pooling / no borrowing | test-commensurate.R (cluster job 32154842) |
| DISCOUNT_PRIOR | bayesDP bdpbinomial (method fixed), 3 histories x 2 discount functions; fixed alpha vs PP_FIXED | p_hat within 0.01, alpha within 0.02; 1e-10 for fixed alpha | test-discount-prior.R |

Suite sizes (2026-10-18): 600 R assertions in CI (Ubuntu, Stan compiled, psborrow2 skipped), 608 on Rockfish (everything),
27 Python tests. CI runs both suites on every push (`.github/workflows/ci.yml`).

Definitions are labelled, never pooled: interval types (equal-tailed credible, Wald, Wilson score, Newcombe hybrid score),
borrowing weights (`a0_fixed`, `a0_posterior_mean`, `rmap_prespecified_informative_weight` vs `rmap_posterior_informative_weight`,
`sam_data_dependent_weight`, `ps_borrow_total`, `pooling_indicator`, `commensurate_tau_posterior_median`, `discount_alpha`), and
prior ESS (`beta_a_plus_b`, `elir`, `moment`, `morita`, `historical_n_pooled`; never averaged across definitions).

## 2. Operating characteristics (simulation)

Simulator: `engines/exec/simulate.R` (one R process per scenario, identical replicate datasets for every configuration;
since 2026-10-27 both endpoints, the historical data fixed or redrawn in every replicate, every replicate through the
analysis dispatcher `run_configuration`, `engines/R/80_simulate.R`).

- **Kickoff demo** (`examples/oc_demo/`, 500 replicates, robust MAP 100): with history 0.20 below the current control rate
  and a one-sided rule P(RD > 0) > 0.975, type I error is 0.03 (no borrowing), 0.92 (pooling), 0.81 (PP a0 = 0.5),
  0.24 (NPP), 0.14 (robust MAP w = 0.2), 0.08 (SAM delta 0.15). Figure: `docs/figures/oc_demo.png`.
- **PSCL** (`examples/oc_demo_pscl/FINDINGS.md`, 1000 replicates x 5 scenarios): unbiased with type I 0.025-0.037 under
  measured imbalance; an outcome drift no covariate explains passes through (type I 0.25 at A = 100).
- **PS_SAM** (`examples/oc_demo_ps_sam/FINDINGS.md`, 1000 replicates x 62 cells, binary and continuous, the binary main
  cells on the PSCL replicates): with prognostic covariates the intervals are too narrow even when the sources agree
  (continuous type I 0.077, coverage 0.844 at the default trim; 0.052 / 0.887 at [0.01, 0.99]); among the tested outcome
  drifts the covariates do not explain, type I is highest around delta or below it (default trim: 0.095 binary, 0.233
  continuous; the grid does not locate the exact worst case); with 600 external controls the default trim drops about
  87% and 49-71 of 1000 fits fail.
- **Full grid** (`examples/oc_full/`, task 3.4): 40 scenarios (effect 0 / +0.15; historical shift -0.20 ... +0.20; homogeneous vs
  heterogeneous history; n_c 30 / 60) x 9 configurations x 1000 replicates, run as a Slurm array on Rockfish
  (`rockfish/oc_array.slurm`, job 32160924; 40 tasks, median 9.4 min each, 0 failed fits). Results: `examples/oc_full/grid_v1/oc_summary.csv`
  (360 rows), figures `oc_rejection_rate.png`, `oc_coverage.png`, `oc_rmse.png` there and `docs/figures/oc_full_nc30_homog.png`.
  Monte Carlo SE of every rejection rate <= 0.016.

  Type I error (true RD = 0) by historical shift, n_c = 30, homogeneous history, one-sided rule P(RD > 0) > 0.975:

  | configuration | -0.20 | -0.10 | 0 | +0.10 | +0.20 |
  |---|---|---|---|---|---|
  | no borrowing | 0.028 | 0.019 | 0.019 | 0.029 | 0.019 |
  | full pooling | 0.918 | 0.349 | 0.026 | 0.002 | 0.000 |
  | power prior a0 = 0.5 | 0.796 | 0.255 | 0.019 | 0.002 | 0.000 |
  | normalized power prior | 0.196 | 0.126 | 0.012 | 0.003 | 0.000 |
  | robust MAP w = 0.2 | 0.111 | 0.078 | 0.011 | 0.010 | 0.005 |
  | SAM delta = 0.15 | 0.072 | 0.095 | 0.027 | 0.027 | 0.018 |
  | test-then-pool alpha = 0.05 | 0.159 | 0.208 | 0.032 | 0.040 | 0.035 |
  | commensurate prior | 0.095 | 0.062 | 0.013 | 0.018 | 0.008 |
  | discount prior (Weibull) | 0.140 | 0.223 | 0.031 | 0.026 | 0.019 |

  Power at RD = +0.15 under agreement (shift 0): no borrowing 0.26, full pooling 0.63, power prior 0.58, NPP 0.50, robust MAP 0.43,
  SAM 0.47, test-then-pool 0.59, commensurate 0.41, discount 0.60. Readings: (i) static borrowing buys power under agreement and
  pays for it with type I error up to 0.92 when the history is optimistic; (ii) every adaptive method is worst at the *moderate*
  shift of -0.10, where the conflict is hard to detect — test-then-pool (0.21) and the discount prior (0.22) still pool most of the
  history there, SAM is near its margin (0.10), robust MAP and commensurate stay below 0.08; (iii) doubling the current control arm
  (n_c = 60) halves the inflation of the data-adaptive methods; (iv) a +-0.05 spread between the three historical studies changes
  nothing material at this scale. Coverage and RMSE panels are in the figures. This grid redrew the historical counts in
  every replicate; `scripts/make_oc_grid.py` now writes fixed histories by default (`--history-mode redraw` reproduces it).
- **Continuous endpoint, fixed history** (`examples/oc_full/continuous_v1/`, 2026-10-27; design, scenario table and review
  record in `docs/design/OC_CONTINUOUS.md`). The historical studies are fixed (one realised history per scenario) and only
  the current trial is simulated, so every number is conditional on that history (Steve, 2026-10-27: fix the history to
  compare methods). 3 histories (homogeneous 3 x 100; heterogeneous 3 x 100 with the same pooled mean; the RBesT Crohn
  placebo arms, lower is better) x 13 drifts (the pooled historical mean is better than the true current-control mean by
  -1 ... +1 current-control SDs; negative = history worse, which favours the treatment) x n_c 20 / 50 (n_t = 2 n_c) x
  effect 0 / 0.4 SD, plus a known-SD block for the homogeneous history: 208 scenarios x 14 configurations x 2,000
  replicates, the same replicate datasets for every configuration and scenario, MAP priors prefit once per history
  (`engines/exec/prefit_map.R`). Rockfish array 32611761 (10 configurations; 52 tasks x 4 scenarios, median 15 min per scenario) and
  array 32614483 (the four stage-3 methods with the same seeds, merged: its no-borrowing reference matched the first run
  in every field), 0 failed fits of 5,824,000; the only engine warnings are test-then-pool's standing note that its
  decisions are frequentist one-sided Wald tests (it reports no posterior, hence no precision gain); Monte Carlo SE <= 0.011 for every rate: a rate p from 2,000
  replicates has MC SE sqrt(p(1 - p) / 2000), 0.0035 at 0.025, 0.0067 at 0.10, 0.0089 at 0.20 (the CSV has each one).
  Results:
  `oc_summary.csv` (2,912 rows, every metric with its MC SE), `oc_results.tar.gz`, `map_priors.json`, figures
  `oc_type1.png`, `oc_power.png`, `oc_coverage.png`, `oc_rmse.png`, `oc_precision_gain.png`, `oc_known_sd.png`; the
  Simulations page has an endpoint selector.

  Type I error by drift, homogeneous history, n_c = 20 (rule P(MD > 0) > 0.975; arm SDs plugged in):

  | configuration | -0.5 | -0.375 | -0.25 | -0.125 | 0 | +0.25 |
  |---|---|---|---|---|---|---|
  | no borrowing | 0.032 | 0.032 | 0.032 | 0.032 | 0.032 | 0.032 |
  | full pooling | 0.791 | 0.547 | 0.277 | 0.094 | 0.016 | 0.001 |
  | power prior a0 = 0.25 | 0.540 | 0.329 | 0.146 | 0.060 | 0.013 | 0.000 |
  | power prior a0 = 0.5 | 0.709 | 0.463 | 0.223 | 0.077 | 0.015 | 0.000 |
  | robust MAP w = 0.2 | 0.115 | 0.096 | 0.066 | 0.037 | 0.013 | 0.006 |
  | robust MAP w = 0.5 | 0.074 | 0.070 | 0.053 | 0.033 | 0.017 | 0.012 |
  | robust MAP w = 0.2, tau HN(SD/8) | 0.157 | 0.142 | 0.093 | 0.049 | 0.011 | 0.005 |
  | robust MAP w = 0.5, tau HN(SD/8) | 0.092 | 0.085 | 0.065 | 0.039 | 0.014 | 0.009 |
  | SAM delta = 0.25 SD | 0.084 | 0.100 | 0.082 | 0.054 | 0.027 | 0.024 |
  | SAM delta = 0.5 SD | 0.108 | 0.134 | 0.113 | 0.068 | 0.031 | 0.025 |
  | test-then-pool alpha = 0.05 | 0.343 | 0.362 | 0.243 | 0.096 | 0.030 | 0.031 |
  | discount prior (Weibull) | 0.298 | 0.315 | 0.220 | 0.089 | 0.029 | 0.032 |
  | normalized power prior | 0.309 | 0.249 | 0.138 | 0.061 | 0.013 | 0.001 |
  | commensurate prior | 0.082 | 0.077 | 0.057 | 0.035 | 0.015 | 0.009 |

  Largest type I error over the 13 evaluated drifts (the drift where it occurs; the rate at that drift with its pointwise
  MC SE, not the SE of a maximum, and not a guaranteed worst case):

  | configuration | homog. n_c 20 | homog. n_c 50 | heterog. n_c 20 | heterog. n_c 50 | Crohn n_c 20 | Crohn n_c 50 |
  |---|---|---|---|---|---|---|
  | no borrowing | 0.032 | 0.030 | 0.032 | 0.030 | 0.025 | 0.018 |
  | full pooling | 1.000 (-1) | 1.000 (-0.75) | 1.000 (-1) | 1.000 (-0.75) | 1.000 (-1) | 1.000 (-0.75) |
  | power prior a0 = 0.25 | 0.991 (-1) | 0.996 (-1) | 0.991 (-1) | 0.996 (-1) | 1.000 (-1) | 1.000 (-0.75) |
  | power prior a0 = 0.5 | 0.999 (-1) | 1.000 (-1) | 0.999 (-1) | 1.000 (-1) | 1.000 (-1) | 1.000 (-0.75) |
  | robust MAP w = 0.2 | 0.115 (-0.5) | 0.090 (-0.375) | 0.071 (-0.75) | 0.056 (-0.75) | 0.119 (-0.75) | 0.096 (-0.5) |
  | robust MAP w = 0.5 | 0.074 (-0.5) | 0.067 (-0.375) | 0.058 (-0.75) | 0.045 (-0.5) | 0.079 (-0.5) | 0.065 (-0.375) |
  | robust MAP w = 0.2, tau HN(SD/8) | 0.157 (-0.5) | 0.131 (-0.375) | 0.118 (-0.75) | 0.086 (-0.5) | 0.151 (-0.5) | 0.125 (-0.375) |
  | robust MAP w = 0.5, tau HN(SD/8) | 0.092 (-0.5) | 0.084 (-0.375) | 0.072 (-0.5) | 0.060 (-0.5) | 0.093 (-0.5) | 0.086 (-0.375) |
  | SAM delta = 0.25 SD | 0.100 (-0.375) | 0.122 (-0.25) | 0.100 (-0.375) | 0.122 (-0.25) | 0.107 (-0.375) | 0.138 (-0.25) |
  | SAM delta = 0.5 SD | 0.134 (-0.375) | 0.200 (-0.25) | 0.134 (-0.375) | 0.200 (-0.25) | 0.153 (-0.375) | 0.231 (-0.25) |
  | test-then-pool alpha = 0.05 | 0.362 (-0.375) | 0.327 (-0.25) | 0.362 (-0.375) | 0.327 (-0.25) | 0.399 (-0.375) | 0.390 (-0.25) |
  | discount prior (Weibull) | 0.315 (-0.375) | 0.265 (-0.25) | 0.315 (-0.375) | 0.265 (-0.25) | 0.366 (-0.375) | 0.327 (-0.25) |
  | normalized power prior | 0.309 (-0.5) | 0.225 (-0.375) | 0.309 (-0.5) | 0.225 (-0.375) | 0.423 (-0.5) | 0.307 (-0.375) |
  | commensurate prior | 0.082 (-0.5) | 0.071 (-0.375) | 0.082 (-0.5) | 0.071 (-0.375) | 0.091 (-0.5) | 0.079 (-0.375) |

  Power (effect 0.4 SD) at drift 0, n_c = 20 / 50: no borrowing 0.32 / 0.63, full pooling 0.67 / 0.96, power prior
  a0 = 0.5 0.63 / 0.94, robust MAP w = 0.2 0.44 / 0.78 (homogeneous history) and 0.36 / 0.68 (heterogeneous), robust
  MAP w = 0.2 with HN(SD/8) 0.50 / 0.84, SAM delta = 0.5 SD 0.55 / 0.90, test-then-pool 0.66 / 0.95, discount prior 0.65 / 0.94, normalized power prior
  0.57 / 0.89, commensurate prior 0.41 / 0.76 (homogeneous history; the Crohn history, with 671 historical patients, gives
  the static methods more: power prior a0 = 0.5 0.67 / 0.97).

  Readings, all conditional on the fixed histories and the 0.975 threshold:
  (i) static borrowing gains the most power under agreement and is badly exposed when the history is worse than the
  current control: at 0.25 SD the type I error is 0.15-0.32 and at 0.5 SD 0.54-0.86 (n_c = 20); a0 = 0.25 of 300
  historical patients still outweighs a current control of 20;
  (ii) robust MAP and SAM bound the inflation without removing it: largest type I error 0.045-0.12 for robust MAP with
  the platform's tau prior, 0.06-0.16 with HN(SD/8), 0.10-0.14 (delta 0.25 SD) and 0.13-0.23 (delta 0.5 SD) for SAM.
  SAM peaks at a moderate drift (0.25-0.375 SD) and its peak grows with n_c (delta 0.5 SD: 0.13 to 0.20 homogeneous,
  0.15 to 0.23 Crohn), because a larger current control makes the "consistent" verdict sharper inside the margin;
  robust MAP peaks further out (0.375-0.75 SD) and its peak shrinks with n_c;
  (iii) protection is paid for in power under agreement (n_c = 20: SAM 0.49-0.56, robust MAP 0.35-0.50, against 0.67-0.69
  for full pooling and 0.32-0.33 without borrowing); no configuration dominates, and power here is at a common threshold, not at
  a common type I error;
  (iv) heterogeneity among the historical studies matters only to robust MAP: with the heterogeneous history its MAP prior
  holds 6-19 patients instead of 46-88 (ELIR, `map_priors.json`), its posterior precision gain at drift 0 falls from
  15-66 to 5-20 patients and its power from 0.44 to 0.36 (n_c = 20); every other configuration gives identical numbers for
  the two synthetic histories: they see only the pooled mean and the total information;
  (v) at drift 0 the history equals the truth, so static borrowing is conservative (full pooling 0.012-0.024, known-SD
  closed form 0.019 at n_c = 20), robust MAP ranges from 0.004 to 0.023 and on the Crohn history is
  below both anchors (0.004-0.010: its MAP prior centres 0.05-0.06 SD on the side that favours the control) and SAM stays near no borrowing (0.020-0.031): a data-dependent
  weight switches borrowing off in the replicates whose current control looks extreme, which are the ones that reject;
  (vi) the plug-in SD alone lifts no borrowing's type I error to 0.029 (n_c = 20) and 0.026 (n_c = 50) by numerical
  integration (simulated 0.018-0.032 across the two tails of the same replicates); with known SDs it is 0.025;
  (vii) under conflict (drift -0.25 SD, effect 0) the 95% interval of the mean difference covers 0.41-0.85 for static
  borrowing, 0.58-0.76 for test-then-pool and the discount prior, 0.75-0.86 for the normalized power prior, 0.74-0.90
  for SAM, 0.88-0.96 for robust MAP and 0.92-0.94 for the commensurate prior;
  (viii) the other direction costs power: with the history 0.5 SD better than the current control (n_c = 20,
  homogeneous), power is 0.004-0.016 for static borrowing, 0.06 for the normalized power prior (it keeps borrowing), 0.12-0.18 for
  robust MAP, 0.17 for the commensurate prior, 0.26-0.27 for SAM and 0.29-0.30 for test-then-pool and the discount prior,
  against 0.32 without borrowing; under large conflict robust MAP's control posterior can be wider than without borrowing (posterior
  precision gain down to -8.9 patients, Crohn, n_c = 50, drift +0.5 SD; the normalized power prior down to -10.7 at
  -0.75 SD), while SAM's never falls below zero;
  (ix) the three methods that test or discount the history as a whole, test-then-pool (alpha 0.05), the discount prior
  (Weibull) and the normalized power prior, keep most of full pooling's power under agreement (n_c = 20: 0.57-0.68)
  but let the most through at moderate drift: largest type I error 0.33-0.40, 0.27-0.37 and 0.23-0.42, at 0.25-0.5 SD,
  where the conflict is real but the test or the discount does not yet see it; the commensurate prior behaves like
  robust MAP (largest type I error 0.07-0.09, power 0.41 / 0.76);
  (x) estimation (effect 0, homogeneous history, n_c = 20; SDs; bias positive = favours the treatment; MC SE <= 0.008):
  borrowing lowers the RMSE only near agreement, and at a quarter-SD conflict every method is back at or near no
  borrowing's RMSE, the static ones with the largest bias:

  | configuration | RMSE -0.25 | RMSE 0 | RMSE +0.25 | bias -0.25 | bias +0.25 | width at 0 |
  |---|---|---|---|---|---|---|
  | no borrowing | 0.277 | 0.277 | 0.277 | -0.001 | -0.001 | 1.063 |
  | full pooling | 0.278 | 0.154 | 0.280 | +0.231 | -0.234 | 0.653 |
  | power prior a0 = 0.25 | 0.253 | 0.164 | 0.255 | +0.192 | -0.195 | 0.733 |
  | power prior a0 = 0.5 | 0.268 | 0.157 | 0.270 | +0.216 | -0.219 | 0.684 |
  | robust MAP w = 0.2 | 0.245 | 0.195 | 0.250 | +0.108 | -0.114 | 0.868 |
  | robust MAP w = 0.5 | 0.251 | 0.213 | 0.254 | +0.077 | -0.082 | 0.923 |
  | robust MAP w = 0.2, tau HN(SD/8) | 0.251 | 0.180 | 0.255 | +0.135 | -0.140 | 0.811 |
  | robust MAP w = 0.5, tau HN(SD/8) | 0.253 | 0.201 | 0.256 | +0.093 | -0.098 | 0.889 |
  | SAM delta = 0.25 SD | 0.268 | 0.220 | 0.269 | +0.065 | -0.070 | 0.860 |
  | SAM delta = 0.5 SD | 0.274 | 0.215 | 0.276 | +0.072 | -0.077 | 0.803 |
  | test-then-pool alpha = 0.05 | 0.304 | 0.191 | 0.304 | +0.125 | -0.131 | 0.671 |
  | discount prior (Weibull) | 0.293 | 0.189 | 0.293 | +0.121 | -0.128 | 0.677 |
  | normalized power prior | 0.256 | 0.164 | 0.259 | +0.183 | -0.184 | 0.735 |
  | commensurate prior | 0.250 | 0.208 | 0.252 | +0.086 | -0.088 | 0.912 |

  Checks: the known-SD block against closed forms for no borrowing, full pooling and both power priors (rejection,
  coverage, bias, RMSE and width in 208 cells: none beyond 3 SEs, using for the rates the binomial SE at the
  closed-form probability, since the estimated SE is near 0 for rare events; the precision gain equals a0 x 300 to 1e-14); no
  borrowing's plug-in type I error against a numerical integral; all 12 non-RMAP configurations identical between the
  two synthetic histories (common random numbers; the four stage-3 methods, too, see the history only through its pooled
  mean and total information); two scenarios re-run with the final code identical field by field; the
  binary simulator unchanged on grid_v1 specs. Not in this grid: PSCL, which needs participant-level data
  (checklist B2).


## 3. Agent reliability

Benchmarks: `benchmark/requests.yaml` (binary, v0.2, 19 annotated requests in four families) and
`benchmark/requests_continuous.yaml` (continuous, 10 requests in the same families, 2026-10-27), scorer `benchmark/score.py`
(deterministic checks: method eligibility, parameter accuracy, missing-information handling, unsupported-request handling,
refusal of outcome-tuned parameters, review questions). Answers are never in the agent's retrieval.

| Round | Date | Backend | Requests | Mean score | Notes |
|---|---|---|---|---|---|
| 1 | 2026-10-17 | Claude Opus 5.5 | 18 | 0.94 (1.00 after fixing two annotation/scorer defects) | `benchmark/runs/20261017T202658-claude/` |
| 2 | 2026-10-18 | Claude Opus 5.5 | 19 | 1.00 in every family; median 45 s, 8 turns | `benchmark/runs/20261018T112131-claude/summary.json` |
| 3 | 2026-10-27 | Claude Opus 5.5, effort high | 19 | 1.00 in every family with prompt planning-v0.4; median 41 s, 8 turns | `benchmark/runs/20261027T121913-claude/summary.json` |
| C1 | 2026-10-27 | Claude Opus 5.5, effort high | 10 continuous | 1.00 in every family; median 45 s, 8 turns | `benchmark/runs/20261027T121215-claude/summary.json` |
| 4 | 2026-10-27 evening | Claude Opus 5.5, effort high | 19 | 1.00 in every family with prompt planning-v0.7 (every ready method on both endpoints, PS_SAM ready); median 35 s, 8 turns | `benchmark/runs/20261027T194655-claude/summary.json` |
| C2 | 2026-10-27 evening | Claude Opus 5.5, effort high | 10 continuous (v0.4: CU02 became the valid NPP request CV05) | 1.00 in every family; median 35 s, 8 turns | `benchmark/runs/20261027T194042-claude/summary.json` |

**Explanation step** (task 4.9, 2026-10-18): the agent explains an executed run from a `get_results` view and submits the text through a gate that checks every quoted number against the results at its quoted rounding; a rejected submission lists the offending numbers. Live smoke on the conflict example (5 configurations, Claude Opus 5.5): verified on the first attempt, 49 numbers checked, 29 s; the text labelled interval types and weight/ESS definitions and declined to compare them across definitions (`scripts/smoke_explain.py`). Correspondence check (plan vs executed calls): part of every run record.

**Continuous (2026-10-27).** Both continuous example runs (RBesT Crohn, 5 configurations; continuous PSCL, 6) were executed on
Rockfish and explained on the laptop from the saved run folders (`scripts/smoke_explain.py --run-dir`; Rockfish has no Claude
login): Crohn verified on the first attempt, 50 numbers checked, 28 s; continuous PSCL verified on the second attempt (the
number check sent the first submission back, as in an earlier trial run), 54 numbers checked, 41 s. In the continuous benchmark
plans the agent used the control mean and the mean difference with N(0, (100 sigma_ref)^2) priors and the `less` direction for
a lower-is-better endpoint, refused to carry a logit-scale heterogeneity prior or a rate-scale SAM margin over to CDAI points,
and reported NPP as not available for continuous data.

A clean score on a benchmark we wrote ourselves shows the plumbing works, not that the agent is reliable. The held-out set
(`benchmark/held_out.yaml`: 15 requests — paraphrases, Chinese-language requests, new request types, misleading, unsupported)
is reserved for the final evaluation and is never tuned against. Robustness (task 4.8): engine crash / timeout / missing R /
remote failure fail one configuration and are reported; tool exceptions return to the agent; a failing LLM backend yields an
error trace (`tests/test_robustness.py`). Gemini backend: untested (no key yet).

## 4. Workflow value

Not started. Protocol sketch: three arms (scripted R, manual dashboard, agent-assisted dashboard), the same three tasks
(configure a comparison, add a sensitivity grid, explain a conflict case), timed, with qualified reviewers checking the plan
and the explanation; see `docs/TASKS.md` 5.9 and the question to Prof. Xu on the kickoff deck.

## 5. Open items that change these numbers

Full OC grid results (section 2); the binary grid with fixed histories, comparable with the continuous one (Steve to
decide); held-out benchmark run (section 3); Gemini backend test; workflow pilot (section 4).
