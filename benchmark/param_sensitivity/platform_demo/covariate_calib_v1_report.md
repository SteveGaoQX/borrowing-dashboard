### Binary with covariates, imbalanced external controls, 50 current controls

Drifts simulated in the window: -0.5,-0.375,-0.25,-0.125,0,0.125,0.25,0.375,0.5 (SD units). Drift = the historical controls' advantage over the current controls' true value, signed in the outcome's good direction: negative drift = the history did worse, so borrowing makes the treatment look better and the type I error rises; positive drift = the history did better, so borrowing can hide a real effect. Power: effect 0.4 SD at drift 0. Decision threshold 0.975 (Bayesian posterior probability; frequentist methods one-sided 0.025). 2000 replicates per cell. Rates in %, changes in percentage points, Monte Carlo SE in brackets.

Participant-level data with covariates; compare PSCL and PS_SAM only with each other. Drift is measured from an oracle-standardised anchor of the realised history (the outcome model refitted on the history, applied to the current patients); SD unit: the marginal SD of the current-control outcome (7.11) for continuous, sqrt(p (1 - p)) at the anchor (0.48) for binary. PSCL is frequentist (one-sided Wald test); PS_SAM re-weights the external controls by propensity score (default trim [0.1, 0.9]). See examples/oc_full/covariate_calib_v1/FINDINGS.md.

No borrowing: type I error 3.2% at its worst drift, power at drift 0 60.2%.

**Power gain at drift 0 within a type I budget.** Budget = the largest type I increase over the ladder's reference at any simulated drift. Reference: no borrowing (paired SE), or the method's own zero-borrowing end when that is a different analysis (marked *, SE from the independent-settings approximation). Each cell gives the gain, the setting, the estimated cost and where it occurs, and the setting's absolute worst type I error. The costs are estimates; the SE of a maximum is pointwise; the uncertainty of choosing a setting on the same replicates is not included (so the gains are optimistic); everything is restricted to the simulated settings and drifts. Gains measured against different references (* rows against the rest) are not a common budget: compare methods on the absolute worst type I error and power (the curves).

| method | parameter | +1 point | +2.5 points | +5 points |
|---|---|---|---|---|
| PSCL* | A, external patients' worth borrowed in total | +0.2 (1.5) at 4 (cost +0.6 at drift -0.5; worst 3.8%) | +2.6 (1.5) at 7 (cost +2.3 at drift -0.5; worst 5.2%) | +5.5 (1.5) at 10 (cost +4.6 at drift -0.5; worst 7.4%) |
| PS_SAM | delta in SD units (trim [0.1, 0.9], vague part: plan default, prior odds 1) | none | none | +16.2 (0.8) at 0.25 (cost +4.5 at drift -0.25; worst 6.8%) |

Every ladder, including the secondary ones (prior odds, trim, vague part), is in the CSV next to this report.

**PSCL, A, external patients' worth borrowed in total** (a larger value borrows more). Changes against the method's own zero-borrowing end (pscl_A0: worst type I 4.2%, power 64.1%).

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0 | 2.7 | 4.2 (+0.375) | 64.1 | +0.0 (0.0) | +0.0 (0.0) (+0) | — |
| 2 | 2.2 | 3.4 (-0.375) | 62.2 | -2.0 (1.5) | +0.0 (0.5) (-0.5) | +0.0 (-0.5), -2.0 |
| 3 | 2.3 | 3.7 (-0.375) | 63.4 | -0.7 (1.5) | +0.1 (0.5) (-0.5) | +0.3 (-0.375), +1.3 |
| 4 | 2.5 | 3.8 (-0.375) | 64.3 | +0.2 (1.5) | +0.6 (0.6) (-0.5) | +0.4 (-0.5), +0.9 |
| 5 | 2.5 | 4.2 (-0.375) | 65.2 | +1.1 (1.5) | +1.2 (0.6) (-0.5) | +0.7 (-0.5), +0.9 |
| 6 | 2.5 | 4.8 (-0.5) | 66.0 | +1.9 (1.5) | +1.9 (0.6) (-0.5) | +0.6 (-0.5), +0.8 |
| 7 | 2.5 | 5.2 (-0.5) | 66.7 | +2.6 (1.5) | +2.3 (0.6) (-0.5) | +0.4 (-0.5), +0.7 |
| 8 | 2.5 | 5.9 (-0.5) | 67.7 | +3.5 (1.5) | +3.0 (0.6) (-0.5) | +0.7 (-0.5), +0.9 |
| 9 | 2.4 | 6.6 (-0.5) | 68.8 | +4.6 (1.5) | +3.7 (0.7) (-0.5) | +0.7 (-0.5), +1.1 |
| 10 | 2.4 | 7.4 (-0.5) | 69.7 | +5.5 (1.5) | +4.6 (0.7) (-0.5) | +0.9 (-0.5), +0.9 |
| 15 | 2.2 | 11.2 (-0.5) | 73.2 | +9.1 (1.5) | +8.4 (0.8) (-0.5) | +3.8 (-0.5), +3.6 |
| 20 | 2.2 | 15.7 (-0.5) | 76.0 | +11.9 (1.4) | +12.8 (0.9) (-0.5) | +4.4 (-0.5), +2.7 |
| 30 | 1.8 | 25.1 (-0.5) | 80.8 | +16.6 (1.4) | +22.2 (1.0) (-0.5) | +9.4 (-0.5), +4.7 |
| 40 | 1.5 | 36.8 (-0.5) | 84.1 | +20.0 (1.3) | +33.9 (1.1) (-0.5) | +11.7 (-0.5), +3.3 |
| 50 | 1.2 | 46.2 (-0.5) | 86.6 | +22.5 (1.3) | +43.3 (1.2) (-0.5) | +9.4 (-0.5), +2.5 |
| 75 | 0.9 | 66.0 (-0.5) | 89.3 | +25.2 (1.3) | +63.1 (1.1) (-0.5) | +19.8 (-0.5), +2.7 |
| 100 | 0.9 | 75.3 (-0.5) | 90.4 | +26.3 (1.3) | +72.5 (1.0) (-0.5) | +9.4 (-0.5), +1.1 |

**PS_SAM, delta in SD units (trim [0.1, 0.9], vague part: plan default, prior odds 1)** (not a monotone borrowing knob: it sets how the weight separates agreement from conflict). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.05 | 3.0 | 6.2 (-0.25) | 75.9 | +15.7 (0.8) | +3.9 (0.4) (-0.25) | — |
| 0.1 | 3.0 | 5.9 (-0.25) | 75.4 | +15.2 (0.8) | +3.6 (0.4) (-0.25) | +0.4 (+0.25), -0.5 |
| 0.15 | 3.1 | 5.9 (-0.25) | 75.4 | +15.2 (0.8) | +3.5 (0.4) (-0.25) | +0.2 (+0.125), +0.0 |
| 0.2 | 3.3 | 6.3 (-0.25) | 75.9 | +15.7 (0.8) | +4.0 (0.4) (-0.25) | +0.4 (-0.25), +0.5 |
| 0.25 | 3.5 | 6.8 (-0.25) | 76.5 | +16.2 (0.8) | +4.5 (0.5) (-0.25) | +0.5 (-0.25), +0.6 |
| 0.35 | 3.8 | 7.6 (-0.25) | 78.8 | +18.6 (0.9) | +5.5 (0.5) (-0.125) | +1.7 (-0.125), +2.3 |
| 0.5 | 3.9 | 10.8 (-0.25) | 82.5 | +22.3 (0.9) | +8.4 (0.6) (-0.25) | +3.1 (-0.25), +3.7 |

![Binary with covariates, imbalanced external controls, 50 current controls](curves_covariate_calib_v1_binary_imbalanced_50.png)


### Continuous with covariates, imbalanced external controls, 50 current controls

Drifts simulated in the window: -0.5,-0.375,-0.25,-0.125,0,0.125,0.25,0.375,0.5 (SD units). Drift = the historical controls' advantage over the current controls' true value, signed in the outcome's good direction: negative drift = the history did worse, so borrowing makes the treatment look better and the type I error rises; positive drift = the history did better, so borrowing can hide a real effect. Power: effect 0.4 SD at drift 0. Decision threshold 0.975 (Bayesian posterior probability; frequentist methods one-sided 0.025). 2000 replicates per cell. Rates in %, changes in percentage points, Monte Carlo SE in brackets.

Participant-level data with covariates; compare PSCL and PS_SAM only with each other. Drift is measured from an oracle-standardised anchor of the realised history (the outcome model refitted on the history, applied to the current patients); SD unit: the marginal SD of the current-control outcome (7.11) for continuous, sqrt(p (1 - p)) at the anchor (0.48) for binary. PSCL is frequentist (one-sided Wald test); PS_SAM re-weights the external controls by propensity score (default trim [0.1, 0.9]). See examples/oc_full/covariate_calib_v1/FINDINGS.md.

No borrowing: type I error 2.2% at its worst drift, power at drift 0 65.6%.

**Power gain at drift 0 within a type I budget.** Budget = the largest type I increase over the ladder's reference at any simulated drift. Reference: no borrowing (paired SE), or the method's own zero-borrowing end when that is a different analysis (marked *, SE from the independent-settings approximation). Each cell gives the gain, the setting, the estimated cost and where it occurs, and the setting's absolute worst type I error. The costs are estimates; the SE of a maximum is pointwise; the uncertainty of choosing a setting on the same replicates is not included (so the gains are optimistic); everything is restricted to the simulated settings and drifts. Gains measured against different references (* rows against the rest) are not a common budget: compare methods on the absolute worst type I error and power (the curves).

| method | parameter | +1 point | +2.5 points | +5 points |
|---|---|---|---|---|
| PSCL* | A, external patients' worth borrowed in total | +1.4 (1.5) at 3 (cost +0.8 at drift -0.5; worst 3.2%) | +3.5 (1.5) at 5 (cost +1.9 at drift -0.5; worst 4.3%) | +7.1 (1.5) at 9 (cost +4.5 at drift -0.5; worst 6.9%) |
| PS_SAM | delta in SD units (trim [0.1, 0.9], vague part: plan default, prior odds 1) | none | none | none |

Every ladder, including the secondary ones (prior odds, trim, vague part), is in the CSV next to this report.

**PSCL, A, external patients' worth borrowed in total** (a larger value borrows more). Changes against the method's own zero-borrowing end (pscl_A0: worst type I 2.5%, power 64.8%).

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0 | 2.5 | 2.5 (+0) | 64.8 | +0.0 (0.0) | +0.0 (0.0) (+0) | — |
| 2 | 2.1 | 2.8 (-0.5) | 65.0 | +0.2 (1.5) | +0.3 (0.5) (-0.5) | +0.3 (-0.5), +0.2 |
| 3 | 2.1 | 3.2 (-0.5) | 66.1 | +1.4 (1.5) | +0.8 (0.5) (-0.5) | +0.5 (-0.5), +1.2 |
| 4 | 2.1 | 3.9 (-0.5) | 67.4 | +2.7 (1.5) | +1.4 (0.6) (-0.5) | +0.6 (-0.5), +1.3 |
| 5 | 2.1 | 4.3 (-0.5) | 68.2 | +3.5 (1.5) | +1.9 (0.6) (-0.5) | +0.5 (-0.5), +0.8 |
| 6 | 2.1 | 5.1 (-0.5) | 69.2 | +4.4 (1.5) | +2.6 (0.6) (-0.5) | +0.7 (-0.5), +0.9 |
| 7 | 2.1 | 5.7 (-0.5) | 70.2 | +5.4 (1.5) | +3.2 (0.6) (-0.5) | +0.6 (-0.5), +1.0 |
| 8 | 2.1 | 6.3 (-0.5) | 70.9 | +6.1 (1.5) | +3.9 (0.6) (-0.5) | +0.6 (-0.5), +0.7 |
| 9 | 2.1 | 6.9 (-0.5) | 71.8 | +7.1 (1.5) | +4.5 (0.7) (-0.5) | +0.6 (-0.5), +0.9 |
| 10 | 2.1 | 7.8 (-0.5) | 72.9 | +8.1 (1.5) | +5.3 (0.7) (-0.5) | +0.8 (-0.5), +1.1 |
| 15 | 2.1 | 11.7 (-0.5) | 76.8 | +12.1 (1.4) | +9.2 (0.8) (-0.5) | +4.0 (-0.5), +3.9 |
| 20 | 2.1 | 15.3 (-0.5) | 79.7 | +14.9 (1.4) | +12.9 (0.9) (-0.5) | +3.6 (-0.5), +2.8 |
| 30 | 2.1 | 26.4 (-0.5) | 84.3 | +19.6 (1.3) | +23.9 (1.0) (-0.5) | +11.0 (-0.5), +4.6 |
| 40 | 2.0 | 38.6 (-0.5) | 87.1 | +22.3 (1.3) | +36.1 (1.1) (-0.5) | +12.2 (-0.5), +2.8 |
| 50 | 1.8 | 47.9 (-0.5) | 89.6 | +24.9 (1.3) | +45.4 (1.2) (-0.5) | +9.3 (-0.5), +2.5 |
| 75 | 1.7 | 67.5 (-0.5) | 92.1 | +27.4 (1.2) | +65.1 (1.1) (-0.5) | +19.7 (-0.5), +2.5 |
| 100 | 1.4 | 78.3 (-0.5) | 94.0 | +29.2 (1.2) | +75.9 (1.0) (-0.5) | +10.8 (-0.5), +1.9 |

**PS_SAM, delta in SD units (trim [0.1, 0.9], vague part: plan default, prior odds 1)** (not a monotone borrowing knob: it sets how the weight separates agreement from conflict). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.05 | 7.0 | 29.7 (-0.375) | 91.5 | +25.9 (1.0) | +27.5 (1.0) (-0.375) | — |
| 0.1 | 6.9 | 26.2 (-0.25) | 91.3 | +25.7 (1.0) | +24.0 (1.0) (-0.25) | +0.3 (+0.5), -0.2 |
| 0.15 | 6.9 | 24.1 (-0.25) | 91.0 | +25.4 (1.0) | +21.9 (0.9) (-0.25) | +0.4 (+0.375), -0.3 |
| 0.2 | 6.9 | 22.6 (-0.25) | 90.7 | +25.1 (1.0) | +20.3 (0.9) (-0.25) | +0.3 (+0.5), -0.3 |
| 0.25 | 6.9 | 21.6 (-0.25) | 90.8 | +25.1 (1.0) | +19.4 (0.9) (-0.25) | +0.2 (+0.5), +0.0 |
| 0.35 | 6.9 | 21.9 (-0.25) | 90.8 | +25.2 (1.0) | +19.6 (0.9) (-0.25) | +0.3 (-0.25), +0.1 |
| 0.5 | 7.0 | 24.8 (-0.25) | 91.1 | +25.5 (1.0) | +22.5 (0.9) (-0.25) | +2.9 (-0.375), +0.3 |

![Continuous with covariates, imbalanced external controls, 50 current controls](curves_covariate_calib_v1_continuous_imbalanced_50.png)

