# PS_SAM operating characteristics (participant-level, binary and continuous)

Run 2026-10-27 on Rockfish, Slurm job 32620194 (62 array tasks, 1 core each, the longest 4.5 min). 1000 replicates per cell.
Every number: `oc_ps_sam_summary.csv` (278 rows: one per cell x configuration). Reproduce from the checkout root on Rockfish:

    sbatch --array=0-61 --export=ALL,OUT_DIR=/scratch4/yxu70/$USER/borrowing-oc/ps_sam_v1 rockfish/oc_ps_sam.slurm
    .venv/bin/python scripts/run_oc_ps_sam.py collect /scratch4/yxu70/$USER/borrowing-oc/ps_sam_v1

`scripts/run_oc_ps_sam.py` draws the replicates with `dynborrow.sim.participants` (the only data-generating code) and
`engines/exec/simulate_participant_level.R` fits every replicate x configuration through `run_configuration`, the
dispatcher of an analysis run, so these are the platform engine's numbers, checks included. The collector refuses result
files whose design differs from the script's.

## Design

- **Data.** Current trial 100 treated + 50 controls; 300 external controls (one external study), redrawn in every
  replicate, as in `examples/oc_demo_pscl`. Four covariates (x1, x2 normal; x3, x4 binary). Binary outcome: logistic in
  the covariates (the PSCL family). Continuous outcome: linear, b0 = 20, beta = (3, -2, 2, 1.5), residual SD 6, marginal
  control SD 7.11 (`CONTINUOUS_PSCL_SCENARIOS`).
- **Truth.** Marginal response rate / mean over the current trial's covariate distribution (quadrature for binary,
  closed form for continuous). Binary: p_control 0.391, true RD 0.153 at the positive effect (logit 0.7). Continuous:
  control mean 21.55, true mean difference 3 (0.42 marginal SDs).
- **Configurations, on the same replicates.** NO_BORROW and FULL_POOL (aggregate anchors); PS_SAM with its defaults
  (trim [0.1, 0.9]; binary delta 0.15, the example plans' clinical margin; continuous delta = 0.2 x the current-control
  sd, on average 1.41, SD 0.15 across replicates); PS_SAM with trim [0.01, 0.99]; continuous only, PS_SAM with a 10
  times narrower vague component N(0, 71.1^2) as a sensitivity check (the plan's vague prior is N(0, 711^2), 100 marginal SDs;
  RWD_lang used 10 outcome SDs).
- **Priors and rule.** Binary Beta(1, 1) for both arms; continuous N(0, 711^2) for both arms, the same in every replicate.
  Reject when P(effect > 0) > 0.975 (4000 posterior draws; engine seed = replicate number for every configuration).
  Coverage: the 95% equal-tailed interval of the effect. The cutoff is the platform's fixed rule, not calibrated per
  method (the calibration criterion is still open with Steve).
- **Monte Carlo SE.** Rejection rate 0.005 near 0.025, 0.009 near 0.08, 0.016 near 0.5; coverage about 0.007 near 0.95 and 0.012 near 0.85.
- **Same data as PSCL.** The binary main cells use the seeds of `scripts/run_oc_pscl.py`, so their replicates are those
  of `examples/oc_demo_pscl`. Check: the NO_BORROW and FULL_POOL results reproduce all 120 anchor numbers stored there
  exactly. The PSCL column below (total_borrow 50, Wald rule, from `oc_demo_pscl`) is therefore on the same datasets,
  but with a different decision rule.

| main grid | external population | binary: true external rate | continuous: true external mean |
|---|---|---|---|
| balanced | same covariates and outcome model | 0.391 | 21.55 |
| imbalanced | covariates shifted 0.5 SD; same outcome model | 0.434 | 22.48 |
| poor_overlap | covariates shifted 1.5 SD, spread x 0.6 (the main-effects PS model is then misspecified) | 0.517 | 24.22 |
| imbalanced_drift | as imbalanced, plus an outcome drift no covariate explains: +0.6 logit / +3 | 0.565 | 25.48 |
| imbalanced_drift_neg | as imbalanced, drift -0.6 logit / -3 (external controls worse) | 0.310 | 19.48 |

After PS adjustment the binary drifts are +0.131 and -0.118 on the rate scale, both smaller than delta 0.15; the
continuous drifts (+-3) are about twice the continuous delta.

**Sweep grid** (added after design review round 1, same configurations): outcome drift of several sizes with balanced
covariates (binary -1.0 ... +1.0 logit; continuous -6 ... +6), 150 and 600 external controls, a 1.5 SD shift with equal
spread (no PS-model misspecification), the balanced case with non-prognostic covariates (same marginal rate / mean and
SD; the mechanism check of finding 1), and for binary a low event rate (p_control 0.116).

## Main grid, binary

**Type I error (true RD = 0; nominal 0.025)**

| scenario | NO_BORROW | PS_SAM default trim | PS_SAM trim 0.01-0.99 | FULL_POOL | PSCL A=50 (same data) |
|---|---|---|---|---|---|
| balanced | 0.027 | 0.036 | 0.032 | 0.029 | 0.035 |
| imbalanced | 0.032 | 0.053 | 0.041 | 0.006 | 0.030 |
| poor_overlap | 0.020 | 0.025 | 0.024 | 0.001 | 0.037 |
| imbalanced_drift | 0.019 | 0.019 | 0.020 | 0.000 | 0.000 |
| imbalanced_drift_neg | 0.026 | 0.072 | 0.081 | 0.252 | 0.151 |

**Power (true RD = 0.153)**

| scenario | NO_BORROW | PS_SAM default trim | PS_SAM trim 0.01-0.99 | FULL_POOL | PSCL A=50 (same data) |
|---|---|---|---|---|---|
| balanced | 0.425 | 0.629 | 0.639 | 0.768 | 0.692 |
| imbalanced | 0.438 | 0.592 | 0.602 | 0.546 | 0.666 |
| poor_overlap | 0.415 | 0.425 | 0.431 | 0.114 | 0.488 |
| imbalanced_drift | 0.441 | 0.420 | 0.398 | 0.026 | 0.296 |
| imbalanced_drift_neg | 0.405 | 0.474 | 0.497 | 0.968 | 0.897 |

**Coverage of the 95% interval of the RD (true RD = 0)**

| scenario | NO_BORROW | PS_SAM default trim | PS_SAM trim 0.01-0.99 | FULL_POOL | PSCL A=50 (same data) |
|---|---|---|---|---|---|
| balanced | 0.945 | 0.916 | 0.923 | 0.941 | 0.929 |
| imbalanced | 0.943 | 0.920 | 0.929 | 0.893 | 0.951 |
| poor_overlap | 0.965 | 0.956 | 0.957 | 0.537 | 0.945 |
| imbalanced_drift | 0.961 | 0.920 | 0.907 | 0.238 | 0.817 |
| imbalanced_drift_neg | 0.941 | 0.896 | 0.889 | 0.746 | 0.844 |

**Bias of the control rate (true RD = 0)**

| scenario | NO_BORROW | PS_SAM default trim | PS_SAM trim 0.01-0.99 | FULL_POOL | PSCL A=50 (same data) |
|---|---|---|---|---|---|
| balanced | +0.004 | +0.002 | +0.002 | +0.000 | -0.000 |
| imbalanced | +0.001 | -0.005 | -0.000 | +0.037 | -0.000 |
| poor_overlap | +0.003 | +0.002 | +0.002 | +0.106 | +0.002 |
| imbalanced_drift | +0.006 | +0.020 | +0.022 | +0.150 | +0.066 |
| imbalanced_drift_neg | +0.005 | -0.010 | -0.013 | -0.066 | -0.056 |

## Main grid, continuous

**Type I error (true mean difference = 0; nominal 0.025)**

| scenario | NO_BORROW | PS_SAM default | PS_SAM trim 0.01-0.99 | PS_SAM vague 10 SD | FULL_POOL |
|---|---|---|---|---|---|
| balanced | 0.024 | 0.077 | 0.052 | 0.067 | 0.024 |
| imbalanced | 0.025 | 0.065 | 0.038 | 0.059 | 0.002 |
| poor_overlap | 0.030 | 0.027 | 0.024 | 0.030 | 0.000 |
| imbalanced_drift | 0.023 | 0.017 | 0.018 | 0.019 | 0.000 |
| imbalanced_drift_neg | 0.020 | 0.125 | 0.172 | 0.060 | 0.592 |

**Power (true mean difference = 3)**

| scenario | NO_BORROW | PS_SAM default | PS_SAM trim 0.01-0.99 | PS_SAM vague 10 SD | FULL_POOL |
|---|---|---|---|---|---|
| balanced | 0.739 | 0.911 | 0.933 | 0.896 | 0.971 |
| imbalanced | 0.665 | 0.884 | 0.879 | 0.860 | 0.759 |
| poor_overlap | 0.691 | 0.709 | 0.702 | 0.707 | 0.138 |
| imbalanced_drift | 0.691 | 0.493 | 0.460 | 0.584 | 0.006 |
| imbalanced_drift_neg | 0.688 | 0.744 | 0.763 | 0.713 | 1.000 |

**Coverage (true mean difference = 0)**

| scenario | NO_BORROW | PS_SAM default | PS_SAM trim 0.01-0.99 | PS_SAM vague 10 SD | FULL_POOL |
|---|---|---|---|---|---|
| balanced | 0.943 | 0.844 | 0.887 | 0.859 | 0.951 |
| imbalanced | 0.950 | 0.894 | 0.908 | 0.901 | 0.808 |
| poor_overlap | 0.936 | 0.926 | 0.928 | 0.926 | 0.150 |
| imbalanced_drift | 0.950 | 0.796 | 0.796 | 0.889 | 0.012 |
| imbalanced_drift_neg | 0.944 | 0.847 | 0.804 | 0.912 | 0.408 |

**Bias of the control mean (true mean difference = 0)**

| scenario | NO_BORROW | PS_SAM default | PS_SAM trim 0.01-0.99 | PS_SAM vague 10 SD | FULL_POOL |
|---|---|---|---|---|---|
| balanced | -0.015 | -0.024 | -0.010 | -0.020 | +0.005 |
| imbalanced | -0.042 | -0.216 | +0.001 | -0.180 | +0.785 |
| poor_overlap | +0.033 | +0.121 | +0.167 | +0.083 | +2.353 |
| imbalanced_drift | +0.010 | +0.848 | +0.798 | +0.457 | +3.343 |
| imbalanced_drift_neg | +0.037 | -0.609 | -0.769 | -0.246 | -1.754 |

## PS-SAM weight and propensity-score diagnostics (main grid, true effect 0; default trim / trim 0.01-0.99)

| scenario | mean SAM weight | 10th-50th-90th percentile of the weight | posterior weight of the informative part | Kish n* | external controls trimmed | largest abs SMD after weighting |
|---|---|---|---|---|---|---|
| balanced | 0.63 / 0.63 | 0.20-0.71-0.90 / 0.21-0.71-0.90 | 0.78 / 0.79 | 247 / 274 | 12% / 0% | 0.11 / 0.01 |
| imbalanced | 0.59 / 0.62 | 0.13-0.68-0.90 / 0.17-0.71-0.90 | 0.74 / 0.77 | 107 / 152 | 48% / 1% | 0.24 / 0.05 |
| poor_overlap | 0.30 / 0.29 | 0.00-0.13-0.84 / 0.00-0.11-0.85 | 0.37 / 0.36 | 10 / 12 | 92% / 67% | 0.92 / 0.95 |
| imbalanced_drift | 0.33 / 0.27 | 0.01-0.21-0.83 / 0.01-0.15-0.76 | 0.43 / 0.36 | 108 / 153 | 47% / 1% | 0.24 / 0.05 |
| imbalanced_drift_neg | 0.25 / 0.30 | 0.00-0.11-0.75 / 0.01-0.20-0.81 | 0.33 / 0.39 | 109 / 154 | 47% / 1% | 0.24 / 0.05 |
| continuous_balanced | 0.50 / 0.51 | 0.24-0.54-0.70 / 0.25-0.55-0.70 | 0.99 / 0.99 | 249 / 274 | 12% / 0% | 0.10 / 0.01 |
| continuous_imbalanced | 0.45 / 0.47 | 0.16-0.47-0.69 / 0.20-0.50-0.70 | 0.98 / 0.99 | 107 / 151 | 48% / 1% | 0.24 / 0.05 |
| continuous_poor_overlap | 0.28 / 0.28 | 0.01-0.22-0.65 / 0.01-0.22-0.63 | 0.84 / 0.84 | 10 / 12 | 92% / 68% | 0.93 / 0.97 |
| continuous_imbalanced_drift | 0.12 / 0.08 | 0.01-0.06-0.33 / 0.01-0.04-0.20 | 0.61 / 0.47 | 109 / 154 | 47% / 1% | 0.24 / 0.05 |
| continuous_imbalanced_drift_neg | 0.06 / 0.08 | 0.00-0.02-0.15 / 0.01-0.04-0.20 | 0.39 / 0.47 | 109 / 154 | 47% / 1% | 0.24 / 0.05 |

"SAM weight" is the prior mixture weight w of the informative component (the number PS_SAM reports); "posterior weight"
is that component's weight after the current data update the mixture (RBesT `postmix`).

## Sweep grid

**Binary: rejection rate (coverage of the RD interval)**

| scenario | effect | NO_BORROW | PS_SAM default trim | PS_SAM trim 0.01-0.99 | FULL_POOL |
|---|---|---|---|---|---|
| balanced, drift -1.0 | 0 | 0.021 (0.964) | 0.044 (0.940) | 0.050 (0.934) | 0.868 (0.131) |
| balanced, drift -1.0 | positive | 0.418 (0.959) | 0.432 (0.931) | 0.430 (0.925) | 1.000 (0.175) |
| balanced, drift -0.6 | 0 | 0.023 (0.949) | 0.095 (0.880) | 0.100 (0.875) | 0.474 (0.525) |
| balanced, drift -0.6 | positive | 0.445 (0.962) | 0.530 (0.889) | 0.517 (0.885) | 0.994 (0.575) |
| balanced, drift -0.3 | 0 | 0.034 (0.941) | 0.084 (0.894) | 0.091 (0.888) | 0.173 (0.821) |
| balanced, drift -0.3 | positive | 0.401 (0.946) | 0.609 (0.900) | 0.616 (0.902) | 0.962 (0.855) |
| balanced, drift +0.3 | 0 | 0.025 (0.950) | 0.022 (0.902) | 0.023 (0.904) | 0.001 (0.850) |
| balanced, drift +0.3 | positive | 0.438 (0.944) | 0.486 (0.894) | 0.477 (0.891) | 0.401 (0.824) |
| balanced, drift +0.6 | 0 | 0.020 (0.951) | 0.019 (0.899) | 0.020 (0.889) | 0.000 (0.498) |
| balanced, drift +0.6 | positive | 0.398 (0.951) | 0.374 (0.891) | 0.361 (0.887) | 0.102 (0.459) |
| balanced, drift +1.0 | 0 | 0.019 (0.960) | 0.020 (0.941) | 0.020 (0.942) | 0.000 (0.077) |
| balanced, drift +1.0 | positive | 0.410 (0.941) | 0.391 (0.922) | 0.395 (0.924) | 0.001 (0.065) |
| balanced, 150 external | 0 | 0.028 (0.945) | 0.039 (0.931) | 0.040 (0.930) | 0.027 (0.943) |
| balanced, 150 external | positive | 0.414 (0.947) | 0.591 (0.931) | 0.591 (0.931) | 0.690 (0.945) |
| balanced, 600 external | 0 | 0.028 (0.952) | 0.054 (0.904) [69 failed] | 0.034 (0.942) | 0.029 (0.953) |
| balanced, 600 external | positive | 0.432 (0.951) | 0.498 (0.920) [71 failed] | 0.690 (0.930) | 0.830 (0.957) |
| shift 1.5 SD, equal spread | 0 | 0.036 (0.945) | 0.037 (0.943) | 0.035 (0.947) | 0.000 (0.533) |
| shift 1.5 SD, equal spread | positive | 0.411 (0.956) | 0.453 (0.945) | 0.439 (0.942) | 0.123 (0.525) |
| balanced, non-prognostic covariates | 0 | 0.028 (0.948) | 0.034 (0.940) | 0.033 (0.940) | 0.029 (0.948) |
| balanced, non-prognostic covariates | positive | 0.507 (0.962) | 0.717 (0.952) | 0.724 (0.955) | 0.875 (0.961) |
| balanced, low event rate (0.116) | 0 | 0.018 (0.953) | 0.043 (0.929) | 0.040 (0.932) | 0.030 (0.944) |
| balanced, low event rate (0.116) | positive | 0.227 (0.964) | 0.517 (0.954) | 0.521 (0.960) | 0.564 (0.956) |

True external rate with drift -1.0 / -0.6 / -0.3 / +0.3 / +0.6 / +1.0 logit: 0.208 / 0.274 / 0.330 / 0.456 / 0.522 / 0.609
(current 0.391). Mean SAM weight (default trim): 0.09 / 0.30 / 0.52 / 0.51 / 0.28 / 0.06.

**Continuous: rejection rate (coverage of the mean-difference interval)**

| scenario | effect | NO_BORROW | PS_SAM default | PS_SAM trim 0.01-0.99 | PS_SAM vague 10 SD | FULL_POOL |
|---|---|---|---|---|---|---|
| balanced, drift -6 | 0 | 0.030 (0.941) | 0.032 (0.938) | 0.032 (0.938) | 0.032 (0.938) | 1.000 (0.000) |
| balanced, drift -6 | positive | 0.703 (0.953) | 0.696 (0.953) | 0.696 (0.953) | 0.698 (0.953) | 1.000 (0.000) |
| balanced, drift -3 | 0 | 0.033 (0.947) | 0.185 (0.805) | 0.198 (0.785) | 0.090 (0.895) | 0.896 (0.104) |
| balanced, drift -3 | positive | 0.664 (0.946) | 0.745 (0.819) | 0.725 (0.800) | 0.696 (0.893) | 1.000 (0.112) |
| balanced, drift -1.5 | 0 | 0.024 (0.949) | 0.233 (0.759) | 0.249 (0.743) | 0.149 (0.837) | 0.366 (0.632) |
| balanced, drift -1.5 | positive | 0.674 (0.959) | 0.920 (0.755) | 0.921 (0.745) | 0.845 (0.842) | 1.000 (0.628) |
| balanced, drift +1.5 | 0 | 0.029 (0.945) | 0.009 (0.728) | 0.004 (0.728) | 0.013 (0.811) | 0.000 (0.627) |
| balanced, drift +1.5 | positive | 0.703 (0.945) | 0.599 (0.754) | 0.607 (0.739) | 0.639 (0.836) | 0.587 (0.658) |
| balanced, drift +3 | 0 | 0.022 (0.956) | 0.013 (0.828) | 0.016 (0.806) | 0.017 (0.909) | 0.000 (0.119) |
| balanced, drift +3 | positive | 0.696 (0.943) | 0.437 (0.810) | 0.411 (0.797) | 0.553 (0.888) | 0.081 (0.120) |
| balanced, drift +6 | 0 | 0.024 (0.949) | 0.025 (0.947) | 0.025 (0.947) | 0.025 (0.947) | 0.000 (0.000) |
| balanced, drift +6 | positive | 0.664 (0.957) | 0.658 (0.954) | 0.662 (0.955) | 0.665 (0.955) | 0.000 (0.000) |
| balanced, 150 external | 0 | 0.027 (0.944) | 0.043 (0.907) | 0.043 (0.908) | 0.039 (0.914) | 0.025 (0.952) |
| balanced, 150 external | positive | 0.674 (0.950) | 0.882 (0.911) | 0.882 (0.911) | 0.863 (0.916) | 0.930 (0.952) |
| balanced, 600 external | 0 | 0.024 (0.950) | 0.082 (0.837) [49 failed] | 0.060 (0.879) | 0.060 (0.885) [49 failed] | 0.026 (0.946) |
| balanced, 600 external | positive | 0.678 (0.943) | 0.676 (0.840) [61 failed] | 0.943 (0.893) | 0.677 (0.890) [61 failed] | 0.981 (0.949) |
| shift 1.5 SD, equal spread | 0 | 0.022 (0.949) | 0.028 (0.937) | 0.023 (0.939) | 0.027 (0.941) | 0.000 (0.203) |
| shift 1.5 SD, equal spread | positive | 0.665 (0.947) | 0.695 (0.938) | 0.689 (0.938) | 0.688 (0.939) | 0.153 (0.195) |
| balanced, non-prognostic covariates | 0 | 0.023 (0.949) | 0.023 (0.949) | 0.022 (0.947) | 0.022 (0.947) | 0.021 (0.950) |
| balanced, non-prognostic covariates | positive | 0.686 (0.963) | 0.942 (0.963) | 0.945 (0.961) | 0.905 (0.963) | 0.964 (0.962) |

Mean SAM weight (default) with drift -6 / -3 / -1.5 / +1.5 / +3 / +6: 0.001 / 0.07 / 0.29 / 0.29 / 0.07 / 0.002; posterior
weight of the informative part 0.001 / 0.43 / 0.89 / 0.88 / 0.44 / 0.003.

## Findings

1. **When the sources agree, PS-SAM's intervals are too narrow in these scenarios (prognostic covariates), most clearly
   for the continuous endpoint.**
   - Continuous balanced, effect 0: type I 0.077 (default trim) and 0.052 (trim 0.01-0.99), coverage 0.844 and 0.887,
     against 0.024 and 0.951 for full pooling on the same data. The SD of the PS-SAM estimate across replicates is 1.15
     (trim 0.01-0.99: 1.01) while its mean posterior SD is 0.84 (0.83). Full pooling: 0.82 and 0.80.
   - Binary balanced: the same direction, smaller: coverage 0.916 / 0.923 against 0.941, type I 0.036 / 0.032
     (estimate SD 0.075 against posterior SD 0.065; with trim 0.01-0.99 0.073 and 0.064).
   - Mechanism, checked: with the same covariate distribution, weighting procedure and marginal rate / SD but an outcome
     that does not depend on the covariates (sweep cells, other seeds), the results are consistent with nominal
     calibration (continuous type I 0.023, coverage 0.949; binary 0.034, 0.940). The PS is fitted on
     the 50 current controls against the external controls, so the weights move the external controls toward the
     covariates of those 50 patients. The informative prior N(ybar*, s*^2/n*) then estimates the outcome mean at that
     sample's covariates: its error shares the current controls' covariate sampling error (variance
     beta'Sigma beta / 50 = 0.29 here), and the posterior treats prior and current data as independent. Default trimming
     makes the weighted external covariate means noisier still (design review round 1 reconstructed this: variance of
     beta' xbar_weighted 0.67 with trim [0.1, 0.9] against 0.30 with [0.01, 0.99]).
   - The vague component matters little here: with the 10 SD vague component the continuous balanced type I is 0.067.

2. **Borrowing gains are real when the external controls differ only in measured covariates.** Power rises from 0.43 to
   0.63 (binary balanced) and from 0.74 to 0.91 (continuous balanced); under imbalance from 0.44 to 0.59 (binary) and from
   0.67 to 0.88 (continuous), where full pooling is biased (control +0.037 / +0.785). These gains come with the type I
   errors of finding 1 (imbalanced: binary 0.053 / 0.041, continuous 0.065 / 0.038 for default / wide trim).

3. **Default trimming leaves imbalance that shows up as bias on the continuous endpoint.** With 50 current : 300 external
   controls the trim [0.1, 0.9] drops 47-48% of the external controls in the imbalanced scenarios (12% under balance) and the
   largest |SMD| after weighting is 0.24 (on average all four covariates negative: -0.19, -0.19, -0.10, -0.09), against 1% dropped and
   0.05 with [0.01, 0.99]. Continuous imbalanced: control-mean bias -0.216 (default) against +0.001; type I 0.065 against
   0.038. Binary: control-rate bias -0.005 against -0.000.

4. **Absolute trimming fails when external controls far outnumber the current controls.** With 600 external controls
   (ratio 12:1) the true PS of a balanced external control is 50/650 = 0.077, below the lower bound 0.1: about 87% are trimmed,
   Kish n* falls to 73-76, and 49-71 of 1000 fits per cell fail (no external control inside the trim range, or the few
   retained binary controls all non-responders). The OC above are over the successful fits only. With trim
   [0.01, 0.99] nothing fails (n* 551-553; continuous type I 0.060, binary 0.034). With 150 external controls (3:1) only
   0.3-0.5% are trimmed and both trims agree.

5. **Outcome drift that the covariates do not explain: SAM catches large conflicts and misses moderate ones.**
   - Continuous (delta about 1.41): a drift of -6 is detected (weight 0.001, type I 0.032), but -3 gives type I 0.185 and
     -1.5 (about delta) 0.233, coverage 0.76-0.81. Binary (delta 0.15): drift -0.6 logit (rate gap -0.118) gives 0.095,
     -0.3 gives 0.084, -1.0 gives 0.044. Among the tested drifts, the largest rejection rates occur around delta or below
     it, not at the largest drift (the grid has no continuous drift below delta, and 0.095 vs 0.084 is within Monte Carlo
     error of each other, so the exact worst case is not located).
   - In the main grid: binary imbalanced_drift_neg 0.072 / 0.081 (PSCL A=50 0.151, full pooling 0.252); continuous
     0.125 / 0.172 (full pooling 0.592).
   - External controls better than the current ones (positive drift) make PS-SAM conservative instead: type I at or below
     0.025, power down (continuous drift +3: 0.437 against 0.696 without borrowing). Coverage still falls (0.73-0.83 at
     +1.5 to +3), because the bias goes the other way.
6. **The vague component's flatness weakens the conflict protection.** RBesT's posterior mixture weights include each
   component's marginal likelihood, and N(0, 711^2) explains any data poorly, so the informative component regains weight
   after the update: continuous drift -3 has prior weight 0.07 but posterior weight 0.43; balanced 0.50 -> 0.99. With the
   10 SD vague component the drift -3 posterior weight is 0.23 and type I 0.090 (default 0.185); drift -1.5 0.149 (0.233);
   main-grid imbalanced_drift_neg 0.060 (0.125). Binary uses Beta(1, 1); its posterior weights also rise after the update
   (balanced 0.63 -> 0.78, drift -0.6 0.30 -> 0.38), and no binary vague-prior sensitivity was run.
7. **Poor overlap: PS-SAM falls back to little borrowing; type I stays near nominal, but some continuous bias remains.**
   92% of external controls trimmed (67-68% with [0.01, 0.99]), Kish n* 10-12, |SMD| after weighting about 0.9 (the PS
   model is misspecified there); type I 0.024-0.030, power at the no-borrowing level. Binary control-rate bias +0.002;
   continuous control-mean bias +0.121 / +0.167 (default / wide trim; MC SE about 0.04), coverage 0.926 / 0.928. With a
   1.5 SD shift and equal spread (correct PS model): 85% trimmed with the default (51-52% with [0.01, 0.99]), n* 14-15,
   |SMD| 0.41-0.49, type I 0.023-0.037, coverage 0.94.
8. **No fits failed in the main grid** (0 of 50,000 PS_SAM fits), nor in the low-event-rate case.
9. **PS_SAM against PSCL on the same binary data** (PSCL total_borrow 50, Wald rule): PSCL gains more power when sources
   agree (0.692 against 0.629 balanced; 0.666 against 0.592 imbalanced) and has higher type I under negative drift (0.151
   against 0.072); poor overlap 0.037 against 0.025. The rules differ, so this is a description, not a matched comparison.

## Design review record

Self-checks (Claude):
1. Purpose and estimand: OC of the platform's PS_SAM as a user would run it (defaults), plus the trim comparison Steve
   asked for; the truth is the current trial's marginal rate / mean, the target of the PS-weighted prior. Verified that
   the binary replicates equal `oc_demo_pscl`'s (120 anchor numbers identical).
2. Cases: the five PSCL shapes cover exchangeable, covariate-explained, poor overlap and both drift directions; checked
   that the PS-adjusted binary drifts are below delta (0.131, 0.118 < 0.15), so the binary grid tests the "conflict
   smaller than delta" regime, while the continuous drift is about twice delta.
3. Unexpected result (finding 1) traced before reporting: non-prognostic ablation run (later added to the grid); the
   prognostic cell reproduced the grid exactly; vague-component sensitivity run (later a configuration).

GPT-6 astra (Codex CLI, reasoning effort high):
- Round 1 (design + first 20 cells): agreed with the metric definitions, the paired comparisons and the seeds; confirmed
  the mechanism of finding 1 by an independent reconstruction and added that default trimming amplifies it; asked for
  (a) a vague-component sensitivity, (b) drift magnitudes around delta with balanced covariates, (c) other external :
  current ratios (absolute trimming fails above 9:1), (d) a large shift without PS-model misspecification, (e) a binary
  non-prognostic ablation and a low event rate, (f) the effect's posterior SD, the delta rule's spread and signed SMDs in
  the output, (g) an absolute output path and a collector that validates the design. All added; the original 80 rows
  were unchanged by the re-run (all 1,920 numeric fields identical, run time excluded).
- Round 2 (this write-up against the CSV): 738 of 742 table entries matched; the 4 others were the PSCL control-bias
  column, which had copied PSCL's RD bias (fixed: the signs under drift were reversed). Also fixed: five rounding slips,
  the coverage MC SE range, finding 5's "worst case" (the grid locates no exact maximum), finding 6's binary sentence (its
  posterior weights also rise), finding 7's "without bias" (continuous poor overlap has a control bias of +0.12 / +0.17),
  finding 1's wording (different seeds in the ablation; "consistent with nominal"), and the collector, which now also
  checks method ids and replicate counts.
- Round 3 (the round-2 fixes, and the register / checklist / docs text written from this file): every round-2 fix
  confirmed and `codebase/CHECKLIST.csv` regenerated byte-identical. Two points in the new short summaries were fixed:
  the Chinese checklist text said PS-SAM removed the bias under imbalance, but the default trim leaves -0.216 on the
  continuous control mean; and the "around delta" and "default trim" qualifiers of finding 5 had been dropped. Three test
  gaps were closed (the summary test now checks every cell x configuration x method; the count checks are tested on the
  result's own counts).

## Limits

- One current-trial size (100 + 50) and one decision rule, not calibrated: equal-type-I comparisons need the calibration
  criterion Steve has not fixed yet.
- External controls redrawn in each replicate (as in `oc_demo_pscl`); the fixed-history design of the continuous grid
  (`examples/oc_full/continuous_v1`) is not used here.
- One external study; main-effects PS model; PS-SAM's PS matching is not exposed and not simulated.
- The failed fits of finding 4 are excluded from that cell's OC (the analysis would stop with an error message).
- The Zhao 2025 simulation table has not been reproduced (B4 to-do).
