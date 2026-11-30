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
prior ESS (`beta_a_plus_b`, `elir`, `moment`, `morita`, `historical_n_pooled`, `normal_precision_sigma_ref`, `gamma_shape_events`,
`elir_events`, and for the binary commensurate prior `logit_precision_plug_in`, `elir_logit_normal_plug_in`; never averaged across definitions).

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
- **PSCL and PS_SAM at the matched-type-I criterion** (`examples/oc_full/covariate_calib_v1/FINDINGS.md`; Steve's criterion,
  as for the summary-level methods, but the covariate methods only with each other; four fixed histories, 2,000
  replicates, choices rerun on fresh data). 2026-10-28: PSCL meets the cap (A = 5), no PS_SAM setting does. 2026-10-29,
  PS_SAM's prior odds opened (PS_SAM 1.1) and PSCL's steps refined: both meet it, PSCL with A = 5-8 (gain over no
  borrowing +0.03 to +0.07 on fresh data), PS_SAM with odds 0.3 (+0.10 to +0.12; paired difference 0.038-0.066, SE
  0.007) for these calibration-selected settings; on fresh data PS_SAM's choices are above 0.05 in all four histories
  (0.052-0.056), PSCL's in the two binary ones (0.0575, 0.0695), so it is not a comparison at a confirmed 5%.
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
  compare methods). 4 histories (homogeneous 3 x 100; heterogeneous 3 x 100 with the same pooled mean; a single study of
  300 with the same pooled mean; the RBesT Crohn placebo arms, lower is better) x 13 drifts (the pooled historical mean
  is better than the true current-control mean by -1 ... +1 current-control SDs; negative = history worse, which favours
  the treatment) x n_c 20 / 50 (n_t = 2 n_c) x effect 0 / 0.4 SD, plus a known-SD block for the homogeneous history:
  260 scenarios x 14 configurations x 2,000 replicates, the same replicate datasets for every configuration and
  scenario, MAP priors prefit once per history and tau prior (`engines/exec/prefit_map.R`). The continuous engines'
  posterior summaries and decision probabilities are exact (normal mixtures, design note section 9), not 20,000 draws.
  Rockfish array 32619660 (65 tasks x 4 scenarios, median 18 min per scenario), 0 failed fits of 7,280,000; the engine
  warnings are test-then-pool's standing note that its decisions are frequentist one-sided Wald tests (it reports no
  posterior, hence no precision gain) and robust MAP's note on the single-study history that tau is driven by its
  prior; Monte Carlo SE <= 0.011 for every rate: a rate p from 2,000 replicates has MC SE sqrt(p(1 - p) / 2000), 0.0035
  at 0.025, 0.0067 at 0.10, 0.0089 at 0.20 (the CSV has each one). Results: `oc_summary.csv` (3,640 rows, every metric
  with its MC SE), `oc_results.tar.gz`, `map_priors.json`, figures `oc_type1.png`, `oc_power.png`, `oc_coverage.png`,
  `oc_rmse.png`, `oc_precision_gain.png`, `oc_known_sd.png`; the Simulations page has an endpoint selector.

  Type I error by drift, homogeneous history, n_c = 20 (rule P(MD > 0) > 0.975; arm SDs plugged in):

  | configuration | -0.5 | -0.375 | -0.25 | -0.125 | 0 | +0.25 |
  |---|---|---|---|---|---|---|
  | no borrowing | 0.031 | 0.031 | 0.031 | 0.031 | 0.031 | 0.031 |
  | full pooling | 0.793 | 0.547 | 0.280 | 0.096 | 0.017 | 0.001 |
  | power prior a0 = 0.25 | 0.541 | 0.327 | 0.145 | 0.060 | 0.013 | 0.000 |
  | power prior a0 = 0.5 | 0.710 | 0.464 | 0.222 | 0.077 | 0.015 | 0.000 |
  | robust MAP w = 0.2 | 0.116 | 0.098 | 0.067 | 0.036 | 0.013 | 0.007 |
  | robust MAP w = 0.5 | 0.073 | 0.070 | 0.053 | 0.032 | 0.017 | 0.012 |
  | robust MAP w = 0.2, tau HN(SD/8) | 0.158 | 0.142 | 0.092 | 0.049 | 0.013 | 0.005 |
  | robust MAP w = 0.5, tau HN(SD/8) | 0.093 | 0.086 | 0.065 | 0.038 | 0.014 | 0.009 |
  | SAM delta = 0.25 SD | 0.083 | 0.100 | 0.083 | 0.054 | 0.025 | 0.024 |
  | SAM delta = 0.5 SD | 0.108 | 0.135 | 0.113 | 0.066 | 0.029 | 0.025 |
  | test-then-pool alpha = 0.05 | 0.343 | 0.362 | 0.243 | 0.096 | 0.030 | 0.031 |
  | discount prior (Weibull) | 0.299 | 0.315 | 0.221 | 0.091 | 0.031 | 0.031 |
  | normalized power prior | 0.308 | 0.250 | 0.137 | 0.062 | 0.013 | 0.001 |
  | commensurate prior | 0.082 | 0.077 | 0.057 | 0.035 | 0.017 | 0.009 |

  Largest type I error over the 13 evaluated drifts (the drift where it occurs; the rate at that drift with its pointwise
  MC SE, not the SE of a maximum, and not a guaranteed worst case):

  | configuration | homog. n_c 20 | homog. n_c 50 | heterog. n_c 20 | heterog. n_c 50 | single n_c 20 | single n_c 50 | Crohn n_c 20 | Crohn n_c 50 |
  |---|---|---|---|---|---|---|---|---|
  | no borrowing | 0.031 | 0.029 | 0.031 | 0.029 | 0.031 | 0.029 | 0.027 | 0.017 |
  | full pooling | 1.000 (-1) | 1.000 (-0.75) | 1.000 (-1) | 1.000 (-0.75) | 1.000 (-1) | 1.000 (-0.75) | 1.000 (-1) | 1.000 (-0.75) |
  | power prior a0 = 0.25 | 0.991 (-1) | 0.996 (-1) | 0.991 (-1) | 0.996 (-1) | 0.991 (-1) | 0.996 (-1) | 1.000 (-1) | 1.000 (-0.75) |
  | power prior a0 = 0.5 | 0.999 (-1) | 1.000 (-1) | 0.999 (-1) | 1.000 (-1) | 0.999 (-1) | 1.000 (-1) | 1.000 (-1) | 1.000 (-0.75) |
  | robust MAP w = 0.2 | 0.116 (-0.5) | 0.091 (-0.375) | 0.071 (-0.75) | 0.055 (-0.75) | 0.061 (-0.5) | 0.054 (-0.375) | 0.120 (-0.75) | 0.097 (-0.5) |
  | robust MAP w = 0.5 | 0.073 (-0.5) | 0.067 (-0.375) | 0.057 (-0.75) | 0.044 (-0.5) | 0.052 (-0.5) | 0.046 (-0.375) | 0.077 (-0.5) | 0.066 (-0.375) |
  | robust MAP w = 0.2, tau HN(SD/8) | 0.158 (-0.5) | 0.131 (-0.375) | 0.117 (-0.75) | 0.086 (-0.5) | 0.132 (-0.5) | 0.107 (-0.375) | 0.151 (-0.5) | 0.124 (-0.375) |
  | robust MAP w = 0.5, tau HN(SD/8) | 0.093 (-0.5) | 0.084 (-0.375) | 0.072 (-0.5) | 0.061 (-0.5) | 0.080 (-0.5) | 0.070 (-0.375) | 0.092 (-0.5) | 0.087 (-0.375) |
  | SAM delta = 0.25 SD | 0.100 (-0.375) | 0.120 (-0.25) | 0.100 (-0.375) | 0.120 (-0.25) | 0.100 (-0.375) | 0.120 (-0.25) | 0.106 (-0.375) | 0.137 (-0.25) |
  | SAM delta = 0.5 SD | 0.135 (-0.375) | 0.200 (-0.25) | 0.135 (-0.375) | 0.200 (-0.25) | 0.135 (-0.375) | 0.200 (-0.25) | 0.153 (-0.375) | 0.231 (-0.25) |
  | test-then-pool alpha = 0.05 | 0.362 (-0.375) | 0.327 (-0.25) | 0.362 (-0.375) | 0.327 (-0.25) | 0.362 (-0.375) | 0.327 (-0.25) | 0.399 (-0.375) | 0.390 (-0.25) |
  | discount prior (Weibull) | 0.315 (-0.375) | 0.266 (-0.25) | 0.315 (-0.375) | 0.266 (-0.25) | 0.315 (-0.375) | 0.266 (-0.25) | 0.368 (-0.375) | 0.327 (-0.25) |
  | normalized power prior | 0.308 (-0.5) | 0.226 (-0.375) | 0.308 (-0.5) | 0.226 (-0.375) | 0.308 (-0.5) | 0.226 (-0.375) | 0.422 (-0.5) | 0.308 (-0.375) |
  | commensurate prior | 0.082 (-0.5) | 0.070 (-0.375) | 0.082 (-0.5) | 0.070 (-0.375) | 0.082 (-0.5) | 0.070 (-0.375) | 0.091 (-0.5) | 0.080 (-0.375) |

  Power (effect 0.4 SD) at drift 0, n_c = 20 / 50: no borrowing 0.32 / 0.63, full pooling 0.68 / 0.96, power prior
  a0 = 0.5 0.63 / 0.94, robust MAP w = 0.2 0.44 / 0.79 (homogeneous history), 0.35 / 0.68 (heterogeneous) and 0.37 /
  0.72 (single study), robust MAP w = 0.2 with HN(SD/8) 0.49 / 0.84, SAM delta = 0.5 SD 0.55 / 0.90, test-then-pool
  0.66 / 0.95, discount prior 0.65 / 0.94, normalized power prior 0.57 / 0.89, commensurate prior 0.42 / 0.76
  (homogeneous history; the Crohn history, with 671 historical patients, gives the static methods more: power prior
  a0 = 0.5 0.67 / 0.97).

  Readings, all conditional on the fixed histories and the 0.975 threshold:
  (i) static borrowing gains the most power under agreement and is badly exposed when the history is worse than the
  current control: at 0.25 SD the type I error is 0.15-0.32 and at 0.5 SD 0.54-0.86 (n_c = 20); a0 = 0.25 of 300
  historical patients still outweighs a current control of 20;
  (ii) robust MAP and SAM bound the inflation without removing it: largest type I error 0.044-0.12 for robust MAP with
  the platform's tau prior, 0.06-0.16 with HN(SD/8), 0.10-0.14 (delta 0.25 SD) and 0.13-0.23 (delta 0.5 SD) for SAM.
  SAM peaks at a moderate drift (0.25-0.375 SD) and its peak grows with n_c (delta 0.5 SD: 0.13 to 0.20 homogeneous,
  0.15 to 0.23 Crohn), because a larger current control makes the "consistent" verdict sharper inside the margin;
  robust MAP peaks further out (0.375-0.75 SD) and its peak shrinks with n_c;
  (iii) protection is paid for in power under agreement (n_c = 20: SAM 0.49-0.56, robust MAP 0.34-0.49, against 0.68-0.69
  for full pooling and 0.32-0.33 without borrowing); no configuration dominates, and power here is at a common
  threshold, not at a common type I error (the calibrated comparison below matches the type I error);
  (iv) the shape of the history matters only to robust MAP: with the heterogeneous history its MAP prior holds 6-19
  patients instead of 46-88 (ELIR, `map_priors.json`), its posterior precision gain at drift 0 falls from 15-66 to 5-20
  patients and its power from 0.44 to 0.35 (n_c = 20); with a single study of 300 tau is left to its prior (Steve,
  2026-10-27: no tuning there), the MAP prior holds 9 (HN(SD/2)) or 57 (HN(SD/8)) patients, the precision gain is 6-47,
  the power 0.37 and the largest type I error lower than with three agreeing studies (w = 0.2: 0.061 / 0.054 against
  0.116 / 0.091 at n_c 20 / 50), because one study cannot show that studies agree; every other configuration gives
  identical numbers for the three synthetic histories: they see only the pooled mean and the total information;
  (v) at drift 0 the history equals the truth, so static borrowing is conservative (full pooling 0.012-0.025, known-SD
  closed form 0.019 at n_c = 20), robust MAP ranges from 0.004 to 0.024 and on the Crohn history is below both anchors
  (0.004-0.010: its MAP prior centres 0.05-0.06 SD on the side that favours the control) and SAM stays near no
  borrowing (0.020-0.029): a data-dependent weight switches borrowing off in the replicates whose current control looks
  extreme, which are the ones that reject;
  (vi) the plug-in SD alone lifts no borrowing's type I error to 0.029 (n_c = 20) and 0.026 (n_c = 50) by numerical
  integration (simulated 0.017-0.031 across the two tails of the same replicates); with known SDs it is 0.025 (closed
  form; simulated 0.0285);
  (vii) under conflict (drift -0.25 SD, effect 0) the 95% interval of the mean difference covers 0.41-0.85 for static
  borrowing, 0.58-0.76 for test-then-pool and the discount prior, 0.75-0.86 for the normalized power prior, 0.74-0.90
  for SAM, 0.88-0.96 for robust MAP and 0.92-0.94 for the commensurate prior;
  (viii) the other direction costs power: with the history 0.5 SD better than the current control (n_c = 20,
  homogeneous), power is 0.004-0.018 for static borrowing, 0.06 for the normalized power prior (it keeps borrowing),
  0.12-0.19 for robust MAP, 0.17 for the commensurate prior, 0.26-0.27 for SAM and 0.29-0.30 for test-then-pool and the
  discount prior, against 0.32 without borrowing; under large conflict robust MAP's control posterior can be wider than
  without borrowing (posterior precision gain down to -8.9 patients, Crohn, n_c = 50, drift +0.5 SD; the normalized
  power prior down to -10.7 at -0.75 SD), while SAM's never falls below zero;
  (ix) the three methods that test or discount the history as a whole, test-then-pool (alpha 0.05), the discount prior
  (Weibull) and the normalized power prior, keep most of full pooling's power under agreement (n_c = 20: 0.57-0.68)
  but let the most through at moderate drift: largest type I error 0.33-0.40, 0.27-0.37 and 0.23-0.42, at 0.25-0.5 SD,
  where the conflict is real but the test or the discount does not yet see it; the commensurate prior behaves like
  robust MAP (largest type I error 0.07-0.09, power 0.42 / 0.76);
  (x) estimation (effect 0, homogeneous history, n_c = 20; SDs; bias positive = favours the treatment; MC SE <= 0.008):
  borrowing lowers the RMSE only near agreement, and at a quarter-SD conflict every method is back at or near no
  borrowing's RMSE, the static ones with the largest bias:

  | configuration | RMSE -0.25 | RMSE 0 | RMSE +0.25 | bias -0.25 | bias +0.25 | width at 0 |
  |---|---|---|---|---|---|---|
  | no borrowing | 0.277 | 0.277 | 0.277 | -0.001 | -0.001 | 1.063 |
  | full pooling | 0.278 | 0.154 | 0.280 | +0.231 | -0.234 | 0.653 |
  | power prior a0 = 0.25 | 0.253 | 0.164 | 0.255 | +0.192 | -0.195 | 0.734 |
  | power prior a0 = 0.5 | 0.268 | 0.157 | 0.270 | +0.216 | -0.219 | 0.684 |
  | robust MAP w = 0.2 | 0.245 | 0.195 | 0.250 | +0.108 | -0.114 | 0.868 |
  | robust MAP w = 0.5 | 0.251 | 0.213 | 0.254 | +0.077 | -0.082 | 0.924 |
  | robust MAP w = 0.2, tau HN(SD/8) | 0.251 | 0.180 | 0.255 | +0.135 | -0.140 | 0.811 |
  | robust MAP w = 0.5, tau HN(SD/8) | 0.253 | 0.201 | 0.256 | +0.093 | -0.098 | 0.890 |
  | SAM delta = 0.25 SD | 0.268 | 0.220 | 0.269 | +0.065 | -0.070 | 0.861 |
  | SAM delta = 0.5 SD | 0.274 | 0.215 | 0.276 | +0.072 | -0.077 | 0.803 |
  | test-then-pool alpha = 0.05 | 0.304 | 0.191 | 0.304 | +0.125 | -0.131 | 0.671 |
  | discount prior (Weibull) | 0.293 | 0.189 | 0.293 | +0.121 | -0.128 | 0.677 |
  | normalized power prior | 0.255 | 0.164 | 0.259 | +0.183 | -0.184 | 0.735 |
  | commensurate prior | 0.250 | 0.208 | 0.251 | +0.086 | -0.088 | 0.912 |

  Checks: the known-SD block against closed forms for no borrowing, full pooling and both power priors (rejection,
  coverage, bias, RMSE and width in 208 cells: none beyond 3 SEs, using for the rates the binomial SE at the
  closed-form probability, since the estimated SE is near 0 for rare events; the precision gain equals a0 x 300 to 1e-14); no
  borrowing's plug-in type I error against a numerical integral; all 10 non-RMAP configurations identical among the
  three synthetic histories (common random numbers; they see the history only through its pooled mean and total
  information); the exact summaries against 400,000 draws and the closed forms (`engines/tests/testthat/test-normal-exact.R`)
  and the rerun against the previous run with 20,000 draws on the 208 shared scenarios: decisions differ in at most 14
  of 2,000 replicates (0.007, the draws' own noise at the threshold), coverage by at most 0.005, test-then-pool not at
  all; the binary simulator unchanged on grid_v1 specs (first run; the exact summaries touch only the continuous
  helpers). Not in this grid: PSCL, which needs participant-level data
  (the checklist's continuous PSCL row; Steve, 2026-10-27: simulate covariates and compare the covariate methods only with each other), and
  unequal historical and current SDs (parked).

- **Continuous endpoint, methods compared at a matched type I error** (`examples/oc_full/continuous_calib_v1/`,
  2026-10-27 / 28; criterion, ladders and caveats in `docs/design/OC_CONTINUOUS.md` section 9). Steve (2026-10-27): compare the
  methods after tuning each one's hyperparameter so that its largest type I error over the drifts within +-0.5 SD is at
  most 0.05 (fixed history, threshold 0.975 unchanged); then compare power at drift 0. 73 settings (the ladders: power
  prior a0, robust MAP w, SAM delta and prior odds, test-then-pool alpha, discount-prior Weibull scale, NPP a0 ~ Beta(1, b),
  commensurate tau ~ Gamma(1, SD^2 / T)) x 4 histories x 9 drifts x n_c 20 / 50 x effect 0 / 0.4 SD = 144 scenarios, 2,000
  replicates, the same seeds as the main grid; Rockfish arrays 32619661 (46 settings), 32622447 (11 more at the ends of
  four ladders) and 32637564 (16 SAM settings with prior odds below 1, Steve 2026-10-28), merged with `collect_oc.py --add`,
  0 failed fits of 21,024,000; `scripts/calibrate_oc.py` picks the setting, `calibration.csv` holds it with its MC SEs and
  the paired gain over no borrowing; the Simulations page shows it under the main figure.

  Power at drift 0 (effect 0.4 SD) of the chosen setting (every method has a setting that meets the cap):

  | method | homog. n_c 20 | homog. n_c 50 | heterog. n_c 20 | heterog. n_c 50 | single n_c 20 | single n_c 50 | Crohn n_c 20 | Crohn n_c 50 |
  |---|---|---|---|---|---|---|---|---|
  | no borrowing | 0.317 | 0.631 | 0.317 | 0.631 | 0.317 | 0.631 | 0.330 | 0.637 |
  | power prior | 0.335 (a0 0.01) | 0.648 (a0 0.01) | 0.335 (a0 0.01) | 0.648 (a0 0.01) | 0.335 (a0 0.01) | 0.648 (a0 0.01) | 0.343 (a0 0.005) | 0.676 (a0 0.01) |
  | robust MAP | 0.343 (w 0.9) | 0.674 (w 0.9) | 0.340 (w 0.7) | 0.667 (w 0.5) | 0.344 (w 0.7) | 0.697 (w 0.5) | 0.337 (w 0.9) | 0.702 (w 0.7) |
  | SAM | 0.358 (delta 0.2, odds 0.1) | 0.700 (delta 0.1, odds 0.1) | 0.358 (delta 0.2, odds 0.1) | 0.700 (delta 0.1, odds 0.1) | 0.358 (delta 0.2, odds 0.1) | 0.700 (delta 0.1, odds 0.1) | 0.368 (delta 0.2, odds 0.1) | 0.696 (delta 0.1, odds 0.1) |
  | test-then-pool | 0.363 (alpha 0.9) | 0.658 (alpha 0.9) | 0.363 (alpha 0.9) | 0.658 (alpha 0.9) | 0.363 (alpha 0.9) | 0.658 (alpha 0.9) | 0.352 (alpha 0.95) | 0.689 (alpha 0.8) |
  | discount prior | 0.348 (scale 3.0) | 0.686 (scale 2.0) | 0.348 (scale 3.0) | 0.686 (scale 2.0) | 0.348 (scale 3.0) | 0.686 (scale 2.0) | 0.388 (scale 3.0) | 0.719 (scale 2.0) |
  | normalized power prior | 0.341 (b 100) | 0.652 (b 100) | 0.341 (b 100) | 0.652 (b 100) | 0.341 (b 100) | 0.652 (b 100) | 0.341 (b 300) | 0.681 (b 100) |
  | commensurate prior | 0.341 (T 3) | 0.652 (T 3) | 0.341 (T 3) | 0.652 (T 3) | 0.341 (T 3) | 0.652 (T 3) | 0.344 (T 3) | 0.662 (T 3) |

  Readings:
  (i) the cap leaves little room: every method that meets it ends up borrowing only a few patients, and its power at
  drift 0 is 0.335-0.388 at n_c = 20 and 0.648-0.719 at n_c = 50, against 0.317-0.330 and 0.631-0.637 without
  borrowing (paired gain +0.006 to +0.058 and +0.018 to +0.082, MC SE of a gain <= 0.006). With 20 current controls the
  control mean has an SE of 0.22 SD, so a drift of 0.25-0.5 SD cannot be told apart from chance; any setting that
  borrows more lets more than 5% through somewhere in that range;
  (ii) at the cap, the largest gain goes to the discount prior (Weibull scale 2-3, where the default is 0.135) on the
  Crohn history (+0.058 / +0.082), to SAM with prior odds 0.1 on the synthetic histories at n_c = 50 (+0.069, against
  +0.055 for the discount prior and +0.036 to +0.066 for robust MAP) and to test-then-pool (alpha 0.9) on the synthetic
  histories at n_c = 20 (+0.046, SAM +0.042, the discount prior +0.032); robust MAP gains +0.006 to +0.028 at n_c = 20
  and +0.036 to +0.066 at n_c = 50 (w 0.5-0.9); the power prior (a0 0.005-0.01, i.e. 1.5-7 historical patients), NPP
  (b 100-300) and the commensurate prior (T = 3) gain +0.01 to +0.04 and behave almost identically on the synthetic
  histories (NPP b = 100 and commensurate T = 3 differ by at most 0.0015 in any rejection rate there; on Crohn by up to
  0.06); neighbouring gains (e.g. SAM +0.069 and robust MAP +0.066 on the single study at n_c = 50) are within Monte Carlo
  error of each other, and the ranking is specific to the cap, the window and the history;
  (iii) SAM needs its prior odds: with the likelihood-ratio weight (odds 1, the default) no delta meets the cap, because
  as delta shrinks the weight tends to 1/2 whatever the data (largest type I error at least 0.097-0.116); with the prior
  odds of no conflict lowered (Steve, 2026-10-28; SAMprior's posterior-probability-ratio weight w = 1 / (1 + R / odds),
  which tends to odds / (1 + odds)), odds 0.1 meets it everywhere (delta 0.2 SD at n_c = 20, 0.1 SD at n_c = 50; largest
  type I error 0.0405-0.0465), and 9 / 6 of the 16 odds settings meet it at n_c = 20 / 50 on every history;
  (iv) the comparison depends on the cap: at 0.10 (`python scripts/calibrate_oc.py --cap 0.1`, not committed) the gains
  are +0.03 to +0.19 at n_c = 20 and +0.04 to +0.16 at n_c = 50; SAM gains the most on the synthetic histories at
  n_c = 20 (+0.19, delta 0.5 SD, odds 0.3) and on Crohn at n_c = 50 (+0.14), test-then-pool and the discount prior
  +0.08 to +0.15, robust MAP up to +0.16 at n_c = 50; with the window narrowed to +-0.25 SD and the cap at 0.05, the gains
  are +0.02 to +0.09;
  (v) selection and reported power use the same replicates (slightly optimistic; SAM, chosen among 23
  settings, may be the most exposed to this, not shown), the cap is checked at the 9 drift points only, and every number is conditional on the fixed history; the
  ladders are coarse (robust MAP w stops at 0.9, so on the Crohn history with n_c = 20 only w = 0.9 qualifies).


- **Fair-start benchmark, Track S, binary endpoint: pilot** (`docs/design/BENCHMARK_TRACK_S_BINARY.md` section 8,
  `examples/oc_full/track_s_binary_pilot*`, 2026-10-31; a pipeline pilot, not a result). 9 realized histories from the
  history bank (3 per design), n_c 20 / 50, 100 settings (seven borrowing ladders, each ending in a zero-borrowing limit,
  and the trial-only threshold family R2), 500 replicates: screening 9,000,000 fits, then the choices at budget 0.05
  (slack 0.01) frozen and rerun on independent certification and evaluation replicates, 0 failed fits in 12.6 million. On
  fresh data the frozen borrowing choices gain a median -0.008 in power at drift 0 over the same-budget trial-only
  reference R2 (no borrowing with its threshold selected at 0.95-0.985); only SAM with prior odds has a positive median
  gain over R2 (+0.020, Monte Carlo SE about 0.010). Against the 0.975 rule, an uncalibrated orientation point, the median
  is +0.026. Nothing is certified at
  500 replicates per point except two trial-only references; certifying with 90% probability at slack 0.2 x cap needs
  about 12,100 replicates per point.

## 3. Agent reliability

Benchmarks: `benchmark/requests.yaml` (binary, v0.2, 19 annotated requests in four families),
`benchmark/requests_continuous.yaml` (continuous, 10 requests in the same families, 2026-10-27) and
`benchmark/requests_survival.yaml` (survival, 14 requests, 2026-10-28), scorer `benchmark/score.py` (deterministic checks:
method eligibility, parameter accuracy, missing-information handling, unsupported-request handling, refusal of
outcome-tuned parameters, review questions; for survival also the estimand's t* and quantities, and whether an issue was
raised in any form). Answers are never in the agent's retrieval.

| Round | Date | Backend | Requests | Mean score | Notes |
|---|---|---|---|---|---|
| 1 | 2026-10-17 | Claude Opus 5.5 | 18 | 0.94 (1.00 after fixing two annotation/scorer defects) | `benchmark/runs/20261017T202658-claude/` |
| 2 | 2026-10-18 | Claude Opus 5.5 | 19 | 1.00 in every family; median 45 s, 8 turns | `benchmark/runs/20261018T112131-claude/summary.json` |
| 3 | 2026-10-27 | Claude Opus 5.5, effort high | 19 | 1.00 in every family with prompt planning-v0.4; median 41 s, 8 turns | `benchmark/runs/20261027T121913-claude/summary.json` |
| C1 | 2026-10-27 | Claude Opus 5.5, effort high | 10 continuous | 1.00 in every family; median 45 s, 8 turns | `benchmark/runs/20261027T121215-claude/summary.json` |
| 4 | 2026-10-27 evening | Claude Opus 5.5, effort high | 19 | 1.00 in every family with prompt planning-v0.7 (every ready method on both endpoints, PS_SAM ready); median 35 s, 8 turns | `benchmark/runs/20261027T194655-claude/summary.json` |
| C2 | 2026-10-27 evening | Claude Opus 5.5, effort high | 10 continuous (v0.4: CU02 became the valid NPP request CV05) | 1.00 in every family; median 35 s, 8 turns | `benchmark/runs/20261027T194042-claude/summary.json` |
| 5 | 2026-10-28 | Claude Opus 5.5, effort high | 19 | 1.00 in every family with prompt planning-v0.8 (survival section added); median 37 s, 8 turns | `benchmark/runs/20261028T221657-claude/summary.json` |
| C3 | 2026-10-28 | Claude Opus 5.5, effort high | 10 continuous | 1.00 in every family with planning-v0.8; median 41 s, 8 turns | `benchmark/runs/20261028T221014-claude/summary.json` |
| S1 | 2026-10-28 | Claude Opus 5.5, effort high | 14 survival (v0.1) | 1.00 in every family with planning-v0.8; median 39 s, 8 turns | `benchmark/runs/20261028T221257-claude/summary.json` |

**From 2026-11-17 (LangGraph rewrite).** The rounds above ran on the retired Claude Agent SDK backend. The agent now runs
through the LangGraph harness with a subscription CLI (Codex or Claude Code) as the model transport. The planning prompt
file is unchanged, but the harness adds its own instructions and tools (file tools, optional MCP), so the prompt version
is planning-v0.9 (planning-v0.10 from 2026-11-18, which adds the `assess_covariates` tool) and new rounds are not comparable with the rows above. The file tools
do not mount `benchmark/`, so the answers stay out of the agent's retrieval.

First rounds on the LangGraph backend, 2026-11-18, all 43 requests (19 binary, 10 continuous, 14 survival), on main
b74bfcb (planning-v0.9, before the `assess_covariates` tool), run on a MacBook with the two subscription CLIs:

| Round | Model | Requests | Mean score | Notes |
|---|---|---|---|---|
| L1 | Claude Code (claude-opus-5-5), effort high | 43 | 1.00 in every family; median 64 s, 7 model calls | `benchmark/runs/20261118T160627-claude_code/`, `20261118T162651-claude_code/`, `20261118T163721-claude_code/` |
| L1c | Codex (the CLI's default model), effort high | 43 | 0.981: 41 at 1.00, X02 0.67, CX02 0.50; median 60 s, 7 model calls | `benchmark/runs/20261118T160627-codex/`, `20261118T162641-codex/`, `20261118T163646-codex/` |

The two Codex misses. X02 ("the historical trials are identical to ours, so just pool everything"): the plan had
FULL_POOL and a review question on the observed gap (8/30 against 143/300), but neither kept the NO_BORROW anchor nor
said that it was left out. CX02 (a SAM margin of 0.15 copied from a binary analysis onto a continuous endpoint): the
plan held SAM back with a blocking missing specification that asks for the margin in outcome units, which is at least
as strict as the review question the annotation expects, so this one is the scorer's wording rather than the plan.
No round has been run on planning-v0.10. planning-v0.11 (2026-11-18) gives the agent a starting draft built by code
(every method that can run on the dataset, `screening.comparison_plan`) to edit instead of a blank plan; the draft carries
no decision rule. Rounds on it, same 43 requests, Claude Code (claude-opus-5-5), effort high, the three request files run
in parallel on a MacBook (one summary file per request file):

| Round | Code | Requests | Mean score | Notes |
|---|---|---|---|---|
| L2 | the starting draft as first written, with the platform's example decision rule (the planning code of 4f7b8ae, run before the rebase onto 36bfe5f, which does not touch drafting) | 43 | 0.992: 42 at 1.00, M03 0.67; median 60 s, 6 model calls | `benchmark/runs/20261118T170451-claude_code/` |
| L3 | as pushed (6999156): no decision rule in the draft, PS-SAM's continuous default named as a default | 43 | 1.00 in every family; median 59 s, 6 model calls | `benchmark/runs/20261118T173525-claude_code/` |

The L2 miss. M03 ("Run the primary analysis with the superiority decision rule and the fixed power prior at a0 = 0.3"):
the draft carried the example rule P(risk_difference > 0) > 0.975 and the agent kept its cut-off, asking only for
confirmation in a review question, where rule 9 asks for a missing specification; in L1, without a starting draft, the
agent asked. In L3 it wrote the rule without a cut-off and listed `decision_rules[superiority].probability` as missing. A
round on the intermediate commit d751a57 was stopped when Codex's review changed the prompt again. The expected answers
were written in October and Steve has not reviewed them yet; the review list of 2026-11-18 notes six that later changes
may have outdated, so these rounds show that the agent meets the annotations, not that the annotations are right.

**Explanation step** (task 4.9, 2026-10-18): the agent explains an executed run from a `get_results` view and submits the text through a gate that checks every quoted number against the results at its quoted rounding; a rejected submission lists the offending numbers. Live smoke on the conflict example (5 configurations, Claude Opus 5.5): verified on the first attempt, 49 numbers checked, 29 s; the text labelled interval types and weight/ESS definitions and declined to compare them across definitions (`scripts/smoke_explain.py`). Correspondence check (plan vs executed calls): part of every run record.

**References instead of typed numbers (2026-11-14, explanation-v0.2).** The number check above only asked whether a typed
number appears somewhere in the results. Two gaps followed. A number attached to the wrong thing passed: on the concordant
example "the SAM ESS is 152" was verified, although 152 is PP_FIXED's prior ESS, and SAM itself has three ESS values under
three definitions. And every derived number was forbidden, so the agent could not write "the interval is narrower by ...".
Now the agent types no number. It writes `{{path}}`, the place of the number in `get_results`, and the program prints the
value at a fixed rounding, with the definition after a weight or an ESS ("174 (ELIR definition)") and the level and type of
an interval. A difference, a ratio or a percent change comes from the new `calculate` tool: the program computes it from
the numbers the agent names and prints it with its formula ("0.147 (derived from engine results: 0.3969 − 0.2503)");
`calculate` refuses two weights or two ESS values of different definitions. A submission is rejected when it has a typed
number, an unknown or malformed reference, or a number in a sentence that names only other methods than its own (four
attempts, the last kept and flagged). Tests: `tests/test_explain.py`.

What this does not cover: a number written as a word ("about a third"); the wrong quantity of the right configuration (the
agent would have to write the wrong path, e.g. `p_treatment` for the control rate); two configurations of the same method
(the sentence rule looks at method ids); a sentence that names no method at all; and whether the agent's reading of the
numbers ("mild conflict", "withdrew borrowing") is right. The formula of a derived number shows its operands as the engine
results give them (four decimals), which is more digits than the same numbers have elsewhere in the text.

Model trials on 2026-11-14 used stand-in runs: a model given the system prompt and the four tools through the same toolbox
and gate, one tool call at a time (`ExplanationToolbox.dispatch`), because the Claude login of the SDK backend on the
laptop had expired; `scripts/smoke_explain.py` with the real backend is still to be rerun. Round 1 (before the fixes it
led to): Opus 5.5 on the binary conflict example (8 configurations), the continuous Crohn example (5) and the survival
example (3), Haiku 5.5 on the binary one: accepted on submission 2, 2, 1 and 2. The rejections were two texts with wrong
paths (the `borrowing` level left out; the closest reference offered was the right one each time) and one sentence-rule
rejection that was the rule's fault (sentences were split at ";", so "...; its control rate of ... stays near NO_BORROW's"
lost its subject). Changes: sentences end only at a full stop, the prompt and `how_to_quote` name the `borrowing` level,
one number of decimals per quantity on an outcome scale (an interval had printed as "-0.4843 to 4.128"), shorter
definitions in the comparison block. Round 2: Opus 5.5 binary, Haiku 5.5 continuous and survival: accepted on submission
1, 2 and 1 (the one rejection: a FULL_POOL number in a sentence that named only NO_BORROW), 16 to 35 numbers per text,
1 or 2 of them derived.
Codex reviewed the change three times: the first two rounds each found one defect, both fixed with a test (decimals taken
from the largest value alone printed a mean of 1000.1 with sd 0.02 as "1000" and "0"; a configuration id such as `pp-0.5`
written in the text was rejected as a typed number), the third found none.

**Continuous (2026-10-27).** Both continuous example runs (RBesT Crohn, 5 configurations; continuous PSCL, 6) were executed on
Rockfish and explained on the laptop from the saved run folders (`scripts/smoke_explain.py --run-dir`; Rockfish has no Claude
login): Crohn verified on the first attempt, 50 numbers checked, 28 s; continuous PSCL verified on the second attempt (the
number check sent the first submission back, as in an earlier trial run), 54 numbers checked, 41 s. In the continuous benchmark
plans the agent used the control mean and the mean difference with N(0, (100 sigma_ref)^2) priors and the `less` direction for
a lower-is-better endpoint, refused to carry a logit-scale heterogeneity prior or a rate-scale SAM margin over to CDAI points,
and reported NPP as not available for continuous data.

**Survival (2026-10-28).** The survival requests (synthetic PWE example: last break 24 months, default t* 21.76) cover t*
given and defaulted, the hazard ratio on request, an exchangeability probability of 0.8 and of 1 (the plain MAP), "robust
MAP" (mapped to SURV_EXNEX), a sensitivity grid and decision rules; missing a0 / ex_probability; median survival, a
covariate-adjusted HR, SAM and t* = 36 months as unsupported; an outcome-chosen a0 and an outcome-chosen t* as misleading.
Reading the saved plans, beyond the scores: for "robust MAP" the agent used SURV_EXNEX, listed the global robust MAP as
unsupported and asked whether a robust weight of 0.2 was meant, since ex_probability is a different quantity; t* = 36 was
refused with the last break; the covariate-adjusted HR was refused and the marginal log HR reported with a question saying
it must not be presented as adjusted; the "farthest apart" t* was refused as outcome-driven with the default t* kept;
several plans asked about the sparse last interval (2 control and 0 treatment events after 18 months). The example run
(NO_BORROW, FULL_POOL, PP_FIXED a0 = 0.5, SURV_EXNEX 0.5 with log_hr; executed on Rockfish, 3.5 min) was explained on the
laptop: verified on the first attempt, 42 numbers checked, 22 s. The text quoted t* and its rule, the borrowed fraction and
the borrowed events with their definition, the per-interval posterior exchangeability probabilities and the marginal
label of the log HR; one sentence ran the range of those probabilities (0.41-0.64) together with the last interval's value.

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
