### Continuous, one historical study (n = 300), 20 current controls

Drifts simulated in the window: -0.5,-0.375,-0.25,-0.125,0,0.125,0.25,0.375,0.5 (SD units). Drift = the historical controls' advantage over the current controls' true value, signed in the outcome's good direction: negative drift = the history did worse, so borrowing makes the treatment look better and the type I error rises; positive drift = the history did better, so borrowing can hide a real effect. Power: effect 0.4 SD at drift 0. Decision threshold 0.975 (Bayesian posterior probability; frequentist methods one-sided 0.025). 2000 replicates per cell. Rates in %, changes in percentage points, Monte Carlo SE in brackets.

Continuous outcome; SD is the outcome SD (sigma = 10, 88 for Crohn). Robust MAP: tau ~ HalfNormal(sigma / 2). Commensurate prior: tau ~ Gamma(shape 1, rate sigma^2 / T). NPP: a0 ~ Beta(1, b). Discount prior: Weibull shape 3. SAM: pooled-normal informative part.

No borrowing: type I error 3.1% at its worst drift, power at drift 0 31.6%.

**Power gain at drift 0 within a type I budget.** Budget = the largest type I increase over the ladder's reference at any simulated drift. Reference: no borrowing (paired SE), or the method's own zero-borrowing end when that is a different analysis (marked *, SE from the independent-settings approximation). Each cell gives the gain, the setting, the estimated cost and where it occurs, and the setting's absolute worst type I error. The costs are estimates; the SE of a maximum is pointwise; the uncertainty of choosing a setting on the same replicates is not included (so the gains are optimistic); everything is restricted to the simulated settings and drifts. Gains measured against different references (* rows against the rest) are not a common budget: compare methods on the absolute worst type I error and power (the curves).

| method | parameter | +1 point | +2.5 points | +5 points |
|---|---|---|---|---|
| PP_FIXED | a0 | +0.8 (0.2) at 0.005 (cost +0.6 at drift -0.5; worst 3.7%) | +1.8 (0.3) at 0.01 (cost +1.4 at drift -0.5; worst 4.5%) | +3.4 (0.5) at 0.02 (cost +3.1 at drift -0.5; worst 6.2%) |
| NPP | b in a0 ~ Beta(1, b) | +0.7 (0.2) at 300 (cost +0.4 at drift -0.5; worst 3.5%) | +2.5 (0.4) at 100 (cost +1.6 at drift -0.5; worst 4.7%) | +5.2 (0.6) at 30 (cost +4.0 at drift -0.5; worst 7.1%) |
| RMAP | robust weight w | +1.4 (0.3) at 0.9 (cost +0.7 at drift -0.5; worst 3.8%) | +4.2 (0.5) at 0.5 (cost +2.1 at drift -0.5; worst 5.2%) | +6.3 (0.6) at 0.05 (cost +3.5 at drift -0.5; worst 6.7%) |
| SAM | delta in SD units (prior odds 1) | none | none | none |
| TEST_THEN_POOL | test level alpha | +2.5 (0.3) at 0.95 (cost +0.8 at drift -0.375; worst 3.9%) | +4.7 (0.5) at 0.9 (cost +1.7 at drift -0.25; worst 4.8%) | +14.5 (0.8) at 0.7 (cost +4.8 at drift -0.25; worst 7.8%) |
| DISCOUNT_PRIOR | Weibull scale | +0.8 (0.2) at 5 (cost +0.2 at drift -0.5; worst 3.4%) | +8.1 (0.6) at 2 (cost +2.5 at drift -0.375; worst 5.6%) | +12.7 (0.8) at 1.5 (cost +4.8 at drift -0.375; worst 7.9%) |
| COMMENSURATE | T (scale of the commensurability prior) | +0.7 (0.2) at 1 (cost +0.4 at drift -0.5; worst 3.5%) | +2.5 (0.4) at 3 (cost +1.5 at drift -0.5; worst 4.6%) | +5.1 (0.6) at 10 (cost +4.0 at drift -0.5; worst 7.0%) |

Every ladder, including the secondary ones (prior odds, trim, vague part), is in the CSV next to this report.

**PP_FIXED, a0** (a larger value borrows more). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.002 | 2.9 | 3.3 (-0.5) | 32.0 | +0.4 (0.2) | +0.2 (0.1) (-0.5) | — |
| 0.005 | 2.7 | 3.7 (-0.5) | 32.4 | +0.8 (0.2) | +0.6 (0.2) (-0.5) | +0.4 (-0.5), +0.4 |
| 0.01 | 2.6 | 4.5 (-0.5) | 33.5 | +1.8 (0.3) | +1.4 (0.3) (-0.5) | +0.8 (-0.5), +1.1 |
| 0.02 | 2.1 | 6.2 (-0.5) | 35.0 | +3.4 (0.5) | +3.1 (0.4) (-0.5) | +1.8 (-0.5), +1.5 |
| 0.05 | 1.7 | 13.2 (-0.5) | 39.8 | +8.2 (0.7) | +10.1 (0.7) (-0.5) | +7.0 (-0.5), +4.8 |
| 0.1 | 0.9 | 27.0 (-0.5) | 46.0 | +14.3 (0.9) | +23.9 (1.0) (-0.5) | +13.8 (-0.5), +6.2 |
| 0.2 | 1.2 | 47.1 (-0.5) | 54.0 | +22.4 (1.0) | +44.0 (1.1) (-0.5) | +20.1 (-0.5), +8.0 |
| 0.3 | 1.5 | 59.1 (-0.5) | 58.7 | +27.0 (1.1) | +56.0 (1.1) (-0.5) | +12.0 (-0.5), +4.6 |
| 0.5 | 1.5 | 71.0 (-0.5) | 63.1 | +31.4 (1.1) | +67.9 (1.0) (-0.5) | +11.9 (-0.5), +4.4 |

**NPP, b in a0 ~ Beta(1, b)** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1000 | 2.9 | 3.3 (-0.5) | 31.9 | +0.2 (0.1) | +0.2 (0.1) (-0.5) | — |
| 300 | 2.7 | 3.5 (-0.5) | 32.4 | +0.7 (0.2) | +0.4 (0.1) (-0.5) | +0.2 (-0.5), +0.5 |
| 100 | 2.5 | 4.7 (-0.5) | 34.1 | +2.5 (0.4) | +1.6 (0.3) (-0.5) | +1.1 (-0.5), +1.8 |
| 30 | 2.1 | 7.1 (-0.5) | 36.9 | +5.2 (0.6) | +4.0 (0.4) (-0.5) | +2.4 (-0.5), +2.7 |
| 10 | 1.5 | 12.0 (-0.5) | 42.3 | +10.7 (0.8) | +8.9 (0.6) (-0.5) | +5.0 (-0.5), +5.4 |
| 5 | 1.1 | 16.6 (-0.5) | 46.1 | +14.4 (0.9) | +13.5 (0.8) (-0.5) | +4.6 (-0.5), +3.8 |
| 2 | 1.2 | 23.8 (-0.5) | 52.5 | +20.9 (1.0) | +20.8 (0.9) (-0.5) | +7.2 (-0.5), +6.4 |
| 1 | 1.4 | 30.9 (-0.5) | 57.1 | +25.4 (1.1) | +27.8 (1.0) (-0.5) | +7.0 (-0.5), +4.5 |

**RMAP, robust weight w** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.9 | 2.6 | 3.8 (-0.5) | 33.0 | +1.4 (0.3) | +0.7 (0.2) (-0.5) | — |
| 0.7 | 2.2 | 4.5 (-0.5) | 34.4 | +2.8 (0.4) | +1.4 (0.3) (-0.5) | +0.8 (-0.375), +1.4 |
| 0.5 | 2.1 | 5.2 (-0.5) | 35.8 | +4.2 (0.5) | +2.1 (0.3) (-0.5) | +0.8 (-0.5), +1.4 |
| 0.3 | 2.1 | 5.9 (-0.5) | 36.8 | +5.1 (0.6) | +2.8 (0.4) (-0.5) | +0.7 (-0.5), +1.0 |
| 0.2 | 2.1 | 6.1 (-0.5) | 37.1 | +5.5 (0.6) | +3.0 (0.4) (-0.5) | +0.5 (-0.375), +0.4 |
| 0.1 | 2.1 | 6.5 (-0.5) | 37.5 | +5.9 (0.6) | +3.4 (0.4) (-0.5) | +0.4 (-0.5), +0.4 |
| 0.05 | 2.0 | 6.7 (-0.5) | 38.0 | +6.3 (0.6) | +3.5 (0.4) (-0.5) | +0.2 (-0.5), +0.4 |

**SAM, delta in SD units (prior odds 1)** (not a monotone borrowing knob: it sets how the weight separates agreement from conflict). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.05 | 1.6 | 10.1 (-0.375) | 47.4 | +15.8 (0.9) | +7.0 (0.6) (-0.375) | — |
| 0.1 | 1.9 | 9.8 (-0.375) | 47.2 | +15.6 (0.9) | +6.8 (0.6) (-0.375) | +0.4 (+0.125), -0.2 |
| 0.15 | 2.5 | 9.7 (-0.375) | 47.7 | +16.1 (0.9) | +6.6 (0.6) (-0.375) | +0.5 (+0), +0.5 |
| 0.2 | 2.5 | 9.8 (-0.375) | 48.1 | +16.5 (0.9) | +6.7 (0.6) (-0.375) | +0.4 (-0.25), +0.5 |
| 0.25 | 2.5 | 10.0 (-0.375) | 48.9 | +17.3 (0.9) | +6.9 (0.6) (-0.375) | +0.4 (-0.25), +0.8 |
| 0.35 | 2.9 | 11.3 (-0.375) | 51.6 | +20.0 (1.0) | +8.2 (0.6) (-0.375) | +1.3 (-0.375), +2.7 |
| 0.5 | 2.9 | 13.5 (-0.375) | 55.4 | +23.7 (1.0) | +10.3 (0.7) (-0.375) | +2.2 (-0.375), +3.7 |

**TEST_THEN_POOL, test level alpha** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.95 | 3.1 | 3.9 (-0.375) | 34.1 | +2.5 (0.3) | +0.8 (0.2) (-0.375) | — |
| 0.9 | 3.2 | 4.8 (-0.25) | 36.3 | +4.7 (0.5) | +1.7 (0.3) (-0.25) | +0.9 (-0.25), +2.2 |
| 0.8 | 3.4 | 6.2 (-0.25) | 41.5 | +9.8 (0.7) | +3.1 (0.4) (-0.25) | +1.5 (-0.25), +5.2 |
| 0.7 | 3.5 | 7.8 (-0.25) | 46.2 | +14.5 (0.8) | +4.8 (0.5) (-0.25) | +1.6 (-0.375), +4.7 |
| 0.5 | 4.0 | 12.0 (-0.25) | 54.5 | +22.9 (0.9) | +8.9 (0.6) (-0.25) | +4.2 (-0.25), +8.4 |
| 0.3 | 4.2 | 17.1 (-0.375) | 60.9 | +29.2 (1.0) | +14.0 (0.8) (-0.375) | +6.0 (-0.375), +6.3 |
| 0.2 | 4.2 | 22.6 (-0.375) | 63.0 | +31.4 (1.1) | +19.4 (0.9) (-0.375) | +5.4 (-0.375), +2.1 |
| 0.1 | 3.6 | 30.1 (-0.375) | 65.5 | +33.9 (1.1) | +27.0 (1.0) (-0.375) | +9.2 (-0.5), +2.5 |
| 0.05 | 3.0 | 36.2 (-0.375) | 66.2 | +34.6 (1.2) | +33.1 (1.1) (-0.375) | +9.3 (-0.5), +0.7 |

**DISCOUNT_PRIOR, Weibull scale** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 5 | 3.0 | 3.4 (-0.5) | 32.5 | +0.8 (0.2) | +0.2 (0.1) (-0.5) | — |
| 3 | 3.0 | 4.2 (-0.375) | 34.8 | +3.1 (0.4) | +1.1 (0.2) (-0.375) | +1.0 (-0.375), +2.3 |
| 2 | 3.1 | 5.6 (-0.375) | 39.8 | +8.1 (0.6) | +2.5 (0.3) (-0.375) | +1.3 (-0.375), +5.0 |
| 1.5 | 3.4 | 7.9 (-0.375) | 44.4 | +12.7 (0.8) | +4.8 (0.5) (-0.375) | +2.3 (-0.375), +4.6 |
| 1 | 3.6 | 11.5 (-0.375) | 51.5 | +19.9 (0.9) | +8.3 (0.6) (-0.375) | +3.6 (-0.375), +7.2 |
| 0.7 | 3.8 | 14.5 (-0.375) | 56.9 | +25.2 (1.0) | +11.4 (0.7) (-0.375) | +3.0 (-0.375), +5.4 |
| 0.5 | 3.8 | 18.2 (-0.375) | 59.7 | +28.0 (1.0) | +15.1 (0.8) (-0.375) | +3.7 (-0.375), +2.8 |
| 0.3 | 3.6 | 23.9 (-0.375) | 62.6 | +30.9 (1.1) | +20.8 (0.9) (-0.375) | +5.8 (-0.375), +2.9 |
| 0.2 | 3.3 | 27.5 (-0.375) | 64.2 | +32.6 (1.1) | +24.4 (1.0) (-0.375) | +5.1 (-0.5), +1.6 |
| 0.135 | 3.1 | 31.4 (-0.375) | 65.2 | +33.6 (1.1) | +28.3 (1.0) (-0.375) | +4.9 (-0.5), +1.0 |

**COMMENSURATE, T (scale of the commensurability prior)** (a larger value borrows more). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.3 | 2.9 | 3.3 (-0.5) | 31.9 | +0.2 (0.1) | +0.2 (0.1) (-0.5) | — |
| 1 | 2.7 | 3.5 (-0.5) | 32.4 | +0.7 (0.2) | +0.4 (0.1) (-0.5) | +0.2 (-0.5), +0.5 |
| 3 | 2.5 | 4.6 (-0.5) | 34.1 | +2.5 (0.4) | +1.5 (0.3) (-0.5) | +1.1 (-0.5), +1.8 |
| 10 | 2.1 | 7.0 (-0.5) | 36.8 | +5.1 (0.6) | +4.0 (0.4) (-0.5) | +2.4 (-0.5), +2.6 |
| 30 | 1.5 | 12.0 (-0.5) | 42.0 | +10.3 (0.8) | +8.9 (0.6) (-0.5) | +5.0 (-0.5), +5.2 |
| 100 | 1.1 | 19.8 (-0.5) | 49.0 | +17.3 (0.9) | +16.7 (0.8) (-0.5) | +7.8 (-0.5), +7.0 |

![Continuous, one historical study (n = 300), 20 current controls](curves_continuous_calib_v1_single1_20.png)


### Continuous, Crohn's disease history (6 studies), 20 current controls

Drifts simulated in the window: -0.5,-0.375,-0.25,-0.125,0,0.125,0.25,0.375,0.5 (SD units). Drift = the historical controls' advantage over the current controls' true value, signed in the outcome's good direction: negative drift = the history did worse, so borrowing makes the treatment look better and the type I error rises; positive drift = the history did better, so borrowing can hide a real effect. Power: effect 0.4 SD at drift 0. Decision threshold 0.975 (Bayesian posterior probability; frequentist methods one-sided 0.025). 2000 replicates per cell. Rates in %, changes in percentage points, Monte Carlo SE in brackets.

Continuous outcome; SD is the outcome SD (sigma = 10, 88 for Crohn). Robust MAP: tau ~ HalfNormal(sigma / 2). Commensurate prior: tau ~ Gamma(shape 1, rate sigma^2 / T). NPP: a0 ~ Beta(1, b). Discount prior: Weibull shape 3. SAM: pooled-normal informative part.

No borrowing: type I error 2.7% at its worst drift, power at drift 0 33.0%.

**Power gain at drift 0 within a type I budget.** Budget = the largest type I increase over the ladder's reference at any simulated drift. Reference: no borrowing (paired SE), or the method's own zero-borrowing end when that is a different analysis (marked *, SE from the independent-settings approximation). Each cell gives the gain, the setting, the estimated cost and where it occurs, and the setting's absolute worst type I error. The costs are estimates; the SE of a maximum is pointwise; the uncertainty of choosing a setting on the same replicates is not included (so the gains are optimistic); everything is restricted to the simulated settings and drifts. Gains measured against different references (* rows against the rest) are not a common budget: compare methods on the absolute worst type I error and power (the curves).

| method | parameter | +1 point | +2.5 points | +5 points |
|---|---|---|---|---|
| PP_FIXED | a0 | +0.6 (0.2) at 0.002 (cost +0.5 at drift -0.5; worst 3.2%) | +1.2 (0.3) at 0.005 (cost +1.3 at drift -0.5; worst 4.0%) | +3.4 (0.5) at 0.01 (cost +3.9 at drift -0.5; worst 6.6%) |
| NPP | b in a0 ~ Beta(1, b) | +0.3 (0.1) at 1000 (cost +0.2 at drift -0.5; worst 2.9%) | +1.1 (0.3) at 300 (cost +1.1 at drift -0.5; worst 3.8%) | +3.5 (0.5) at 100 (cost +3.0 at drift -0.5; worst 5.7%) |
| RMAP | robust weight w | none | +0.7 (0.3) at 0.9 (cost +1.1 at drift -0.5; worst 3.8%) | +2.5 (0.6) at 0.7 (cost +2.5 at drift -0.5; worst 5.2%) |
| SAM | delta in SD units (prior odds 1) | none | none | none |
| TEST_THEN_POOL | test level alpha | none | +2.2 (0.3) at 0.95 (cost +1.3 at drift -0.25; worst 4.0%) | +9.7 (0.7) at 0.8 (cost +4.0 at drift -0.25; worst 6.8%) |
| DISCOUNT_PRIOR | Weibull scale | +1.2 (0.2) at 5 (cost +0.4 at drift -0.375; worst 3.1%) | +5.8 (0.5) at 3 (cost +2.1 at drift -0.375; worst 4.8%) | +11.7 (0.7) at 2 (cost +4.8 at drift -0.375; worst 7.5%) |
| COMMENSURATE | T (scale of the commensurability prior) | +0.7 (0.2) at 1 (cost +0.5 at drift -0.5; worst 3.2%) | +1.4 (0.3) at 3 (cost +1.2 at drift -0.5; worst 4.0%) | +4.8 (0.6) at 10 (cost +4.6 at drift -0.5; worst 7.3%) |

Every ladder, including the secondary ones (prior odds, trim, vague part), is in the CSV next to this report.

**PP_FIXED, a0** (a larger value borrows more). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.002 | 2.5 | 3.2 (-0.5) | 33.6 | +0.6 (0.2) | +0.5 (0.2) (-0.5) | — |
| 0.005 | 2.2 | 4.0 (-0.5) | 34.2 | +1.2 (0.3) | +1.3 (0.3) (-0.5) | +0.8 (-0.5), +0.7 |
| 0.01 | 1.8 | 6.6 (-0.5) | 36.4 | +3.4 (0.5) | +3.9 (0.4) (-0.5) | +2.6 (-0.5), +2.1 |
| 0.02 | 1.5 | 11.5 (-0.5) | 40.5 | +7.4 (0.7) | +8.8 (0.6) (-0.5) | +4.9 (-0.5), +4.1 |
| 0.05 | 1.0 | 30.4 (-0.5) | 49.4 | +16.4 (0.9) | +27.8 (1.0) (-0.5) | +19.0 (-0.5), +8.9 |
| 0.1 | 1.4 | 52.1 (-0.5) | 57.0 | +23.9 (1.0) | +49.5 (1.1) (-0.5) | +21.7 (-0.5), +7.6 |
| 0.2 | 1.7 | 69.0 (-0.5) | 62.8 | +29.8 (1.1) | +66.3 (1.1) (-0.5) | +16.9 (-0.5), +5.9 |
| 0.3 | 1.8 | 76.0 (-0.5) | 65.5 | +32.6 (1.1) | +73.3 (1.0) (-0.5) | +7.0 (-0.5), +2.7 |
| 0.5 | 2.1 | 81.9 (-0.5) | 67.3 | +34.3 (1.2) | +79.2 (0.9) (-0.5) | +5.9 (-0.5), +1.8 |

**NPP, b in a0 ~ Beta(1, b)** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1000 | 2.5 | 2.9 (-0.5) | 33.3 | +0.3 (0.1) | +0.2 (0.1) (-0.5) | — |
| 300 | 2.2 | 3.8 (-0.5) | 34.1 | +1.1 (0.3) | +1.1 (0.2) (-0.5) | +0.8 (-0.5), +0.8 |
| 100 | 1.8 | 5.7 (-0.5) | 36.4 | +3.5 (0.5) | +3.0 (0.4) (-0.5) | +2.0 (-0.5), +2.3 |
| 30 | 1.3 | 10.9 (-0.5) | 41.7 | +8.7 (0.7) | +8.2 (0.6) (-0.5) | +5.2 (-0.5), +5.2 |
| 10 | 1.1 | 17.9 (-0.5) | 49.6 | +16.7 (0.9) | +15.2 (0.8) (-0.5) | +7.0 (-0.5), +8.0 |
| 5 | 1.4 | 22.9 (-0.5) | 54.4 | +21.4 (1.0) | +20.2 (0.9) (-0.5) | +5.0 (-0.5), +4.8 |
| 2 | 1.7 | 34.4 (-0.5) | 59.7 | +26.7 (1.1) | +31.8 (1.0) (-0.5) | +11.6 (-0.5), +5.2 |
| 1 | 1.8 | 42.2 (-0.5) | 62.9 | +29.9 (1.1) | +39.5 (1.1) (-0.5) | +7.8 (-0.5), +3.3 |

**RMAP, robust weight w** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.9 | 1.8 | 3.8 (-0.5) | 33.7 | +0.7 (0.3) | +1.1 (0.2) (-0.5) | — |
| 0.7 | 1.1 | 5.2 (-0.5) | 35.4 | +2.5 (0.6) | +2.5 (0.4) (-0.5) | +1.4 (-0.5), +1.8 |
| 0.5 | 0.9 | 7.8 (-0.5) | 37.4 | +4.4 (0.7) | +5.1 (0.5) (-0.5) | +2.5 (-0.5), +2.0 |
| 0.3 | 0.9 | 10.3 (-0.5) | 39.2 | +6.2 (0.7) | +7.6 (0.6) (-0.5) | +2.6 (-0.5), +1.8 |
| 0.2 | 0.7 | 11.5 (-0.5) | 40.2 | +7.1 (0.8) | +8.8 (0.6) (-0.5) | +1.1 (-0.5), +1.0 |
| 0.1 | 0.7 | 12.8 (-0.5) | 41.1 | +8.1 (0.8) | +10.1 (0.7) (-0.5) | +1.3 (-0.5), +0.9 |
| 0.05 | 0.7 | 13.9 (-0.5) | 41.4 | +8.5 (0.8) | +11.2 (0.7) (-0.5) | +1.2 (-0.5), +0.4 |

**SAM, delta in SD units (prior odds 1)** (not a monotone borrowing knob: it sets how the weight separates agreement from conflict). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.05 | 1.8 | 10.7 (-0.375) | 49.9 | +16.9 (0.9) | +8.0 (0.6) (-0.375) | — |
| 0.1 | 1.9 | 10.2 (-0.375) | 49.5 | +16.5 (0.9) | +7.4 (0.6) (-0.375) | +0.2 (-0.125), -0.4 |
| 0.15 | 2.1 | 10.1 (-0.375) | 49.9 | +16.9 (0.9) | +7.4 (0.6) (-0.375) | +0.3 (+0.125), +0.4 |
| 0.2 | 2.1 | 10.2 (-0.375) | 50.3 | +17.3 (0.9) | +7.5 (0.6) (-0.375) | +0.4 (-0.25), +0.4 |
| 0.25 | 2.4 | 10.6 (-0.375) | 50.9 | +17.9 (0.9) | +7.9 (0.6) (-0.375) | +0.4 (-0.125), +0.6 |
| 0.35 | 2.5 | 12.0 (-0.375) | 52.6 | +19.7 (0.9) | +9.3 (0.7) (-0.375) | +1.4 (-0.375), +1.7 |
| 0.5 | 2.8 | 15.3 (-0.375) | 55.6 | +22.7 (1.0) | +12.7 (0.7) (-0.375) | +3.4 (-0.375), +3.0 |

**TEST_THEN_POOL, test level alpha** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.95 | 2.8 | 4.0 (-0.25) | 35.2 | +2.2 (0.3) | +1.3 (0.3) (-0.25) | — |
| 0.9 | 2.9 | 5.2 (-0.25) | 37.9 | +4.9 (0.5) | +2.5 (0.4) (-0.25) | +1.2 (-0.25), +2.7 |
| 0.8 | 3.3 | 6.8 (-0.25) | 42.6 | +9.7 (0.7) | +4.0 (0.4) (-0.25) | +1.7 (-0.375), +4.8 |
| 0.7 | 3.5 | 8.2 (-0.25) | 46.9 | +13.9 (0.8) | +5.5 (0.5) (-0.25) | +1.7 (-0.375), +4.2 |
| 0.5 | 3.8 | 12.7 (-0.375) | 54.5 | +21.5 (0.9) | +10.0 (0.7) (-0.375) | +4.9 (-0.375), +7.6 |
| 0.3 | 4.0 | 17.8 (-0.375) | 61.3 | +28.3 (1.0) | +15.2 (0.8) (-0.375) | +5.3 (-0.25), +6.8 |
| 0.2 | 4.1 | 22.9 (-0.375) | 63.9 | +30.9 (1.1) | +20.2 (0.9) (-0.375) | +5.2 (-0.5), +2.6 |
| 0.1 | 3.9 | 32.6 (-0.375) | 66.3 | +33.3 (1.1) | +29.9 (1.0) (-0.375) | +9.7 (-0.375), +2.4 |
| 0.05 | 3.4 | 39.9 (-0.375) | 67.7 | +34.6 (1.1) | +37.1 (1.1) (-0.375) | +9.6 (-0.5), +1.3 |

**DISCOUNT_PRIOR, Weibull scale** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 5 | 2.6 | 3.1 (-0.375) | 34.2 | +1.2 (0.2) | +0.4 (0.1) (-0.375) | — |
| 3 | 2.6 | 4.8 (-0.375) | 38.8 | +5.8 (0.5) | +2.1 (0.3) (-0.375) | +1.6 (-0.375), +4.5 |
| 2 | 2.9 | 7.5 (-0.375) | 44.7 | +11.7 (0.7) | +4.8 (0.5) (-0.375) | +2.8 (-0.25), +5.9 |
| 1.5 | 3.0 | 10.5 (-0.375) | 50.3 | +17.3 (0.9) | +7.8 (0.6) (-0.375) | +3.0 (-0.375), +5.6 |
| 1 | 3.2 | 14.2 (-0.375) | 56.0 | +23.0 (1.0) | +11.5 (0.7) (-0.375) | +3.6 (-0.375), +5.7 |
| 0.7 | 3.5 | 17.2 (-0.375) | 60.1 | +27.1 (1.0) | +14.5 (0.8) (-0.375) | +3.2 (-0.5), +4.0 |
| 0.5 | 3.5 | 21.1 (-0.375) | 62.6 | +29.6 (1.1) | +18.4 (0.9) (-0.375) | +3.9 (-0.375), +2.6 |
| 0.3 | 3.4 | 27.7 (-0.375) | 65.0 | +31.9 (1.1) | +24.9 (1.0) (-0.375) | +6.6 (-0.375), +2.3 |
| 0.2 | 3.4 | 32.7 (-0.375) | 66.0 | +33.0 (1.1) | +30.0 (1.0) (-0.375) | +5.0 (-0.375), +1.0 |
| 0.135 | 3.1 | 36.9 (-0.375) | 66.8 | +33.9 (1.1) | +34.2 (1.1) (-0.375) | +5.5 (-0.5), +0.9 |

**COMMENSURATE, T (scale of the commensurability prior)** (a larger value borrows more). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.3 | 2.5 | 2.8 (-0.5) | 33.1 | +0.1 (0.1) | +0.1 (0.1) (-0.5) | — |
| 1 | 2.5 | 3.2 (-0.5) | 33.7 | +0.7 (0.2) | +0.5 (0.2) (-0.5) | +0.5 (-0.5), +0.6 |
| 3 | 2.2 | 4.0 (-0.5) | 34.4 | +1.4 (0.3) | +1.2 (0.2) (-0.5) | +0.7 (-0.375), +0.7 |
| 10 | 1.7 | 7.3 (-0.5) | 37.8 | +4.8 (0.6) | +4.6 (0.5) (-0.5) | +3.3 (-0.5), +3.4 |
| 30 | 1.1 | 12.2 (-0.5) | 43.3 | +10.3 (0.8) | +9.5 (0.7) (-0.5) | +4.9 (-0.5), +5.5 |
| 100 | 1.4 | 20.2 (-0.5) | 51.9 | +18.9 (1.0) | +17.5 (0.8) (-0.5) | +8.0 (-0.5), +8.6 |

![Continuous, Crohn's disease history (6 studies), 20 current controls](curves_continuous_calib_v1_crohn_20.png)

