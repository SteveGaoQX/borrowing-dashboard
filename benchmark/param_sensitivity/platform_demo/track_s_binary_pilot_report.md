### Binary, one historical study (bank history k01), 20 current controls

Drifts simulated in the window: -0.5,-0.375,-0.25,-0.125,0,0.125,0.25,0.375,0.5 (SD units). Drift = the historical controls' advantage over the current controls' true value, signed in the outcome's good direction: negative drift = the history did worse, so borrowing makes the treatment look better and the type I error rises; positive drift = the history did better, so borrowing can hide a real effect. Power: effect 0.4 SD at drift 0. Decision threshold 0.975 (Bayesian posterior probability; frequentist methods one-sided 0.025). 500 replicates per cell. Rates in %, changes in percentage points, Monte Carlo SE in brackets.

Binary outcome; the SD unit is fixed at sqrt(0.30 x 0.70) = 0.458 for every history, so +-0.5 SD is +-0.23 on the rate scale and the effect 0.4 SD is +0.18. Robust MAP: tau ~ HalfNormal(0.5) on the logit scale. Commensurate prior: tau ~ Gamma(shape 1, rate 1 / (0.21 T)). NPP: a0 ~ Beta(1, b). Test-then-pool: chi-square test. SAM: pooled Beta informative part. Each history is one realised history from the history bank; results are conditional on it.

No borrowing: type I error 2.0% at its worst drift, power at drift 0 24.2%.

**Power gain at drift 0 within a type I budget.** Budget = the largest type I increase over the ladder's reference at any simulated drift. Reference: no borrowing (paired SE), or the method's own zero-borrowing end when that is a different analysis (marked *, SE from the independent-settings approximation). Each cell gives the gain, the setting, the estimated cost and where it occurs, and the setting's absolute worst type I error. The costs are estimates; the SE of a maximum is pointwise; the uncertainty of choosing a setting on the same replicates is not included (so the gains are optimistic); everything is restricted to the simulated settings and drifts. Gains measured against different references (* rows against the rest) are not a common budget: compare methods on the absolute worst type I error and power (the curves).

| method | parameter | +1 point | +2.5 points | +5 points |
|---|---|---|---|---|
| PP_FIXED | a0 | +1.4 (0.6) at 0.01 (cost +0.8 at drift -0.375; worst 2.8%) | +1.4 (0.6) at 0.01 (cost +0.8 at drift -0.375; worst 2.8%) | +2.8 (0.7) at 0.02 (cost +2.8 at drift -0.5; worst 4.8%) |
| NPP | b in a0 ~ Beta(1, b) | +2.2 (0.7) at 100 (cost +1.0 at drift -0.5; worst 3.0%) | +2.2 (0.7) at 100 (cost +1.0 at drift -0.5; worst 3.0%) | +4.4 (1.0) at 30 (cost +3.4 at drift -0.5; worst 5.4%) |
| RMAP | robust weight w | +1.2 (0.5) at 0.9 (cost +0.6 at drift -0.375; worst 2.4%) | +5.0 (1.0) at 0.7 (cost +2.4 at drift -0.5; worst 4.4%) | +10.8 (1.4) at 0.3 (cost +4.2 at drift -0.5; worst 6.2%) |
| SAM | delta in SD units (prior odds 1) | none | none | none |
| TEST_THEN_POOL* | test level alpha | +0.0 (0.0) at 1 (cost +0.0 at drift +0; worst 6.4%) | +0.0 (0.0) at 1 (cost +0.0 at drift +0; worst 6.4%) | +8.4 (3.0) at 0.9 (cost +3.2 at drift -0.25; worst 6.4%) |
| DISCOUNT_PRIOR | Weibull scale | +2.4 (0.7) at 3 (cost +1.0 at drift -0.375; worst 3.0%) | +7.6 (1.2) at 2 (cost +2.2 at drift -0.5; worst 4.2%) | +11.6 (1.4) at 1.5 (cost +4.0 at drift -0.25; worst 5.6%) |
| COMMENSURATE* | T (scale of the commensurability prior) | +1.2 (2.9) at 1 (cost +0.4 at drift -0.5; worst 3.2%) | +1.6 (2.9) at 3 (cost +1.6 at drift -0.5; worst 4.4%) | +4.2 (2.9) at 10 (cost +3.0 at drift -0.5; worst 5.8%) |

Every ladder, including the secondary ones (prior odds, trim, vague part), is in the CSV next to this report.

**PP_FIXED, a0** (a larger value borrows more). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0 | 1.4 | 2.0 (-0.5) | 24.2 | +0.0 (0.0) | +0.0 (0.0) (+0) | — |
| 0.002 | 1.4 | 2.4 (-0.5) | 25.2 | +1.0 (0.6) | +0.4 (0.3) (-0.375) | +0.4 (-0.375), +1.0 |
| 0.005 | 1.4 | 2.4 (-0.5) | 25.4 | +1.2 (0.5) | +0.4 (0.3) (-0.5) | +0.2 (-0.125), +0.2 |
| 0.01 | 0.6 | 2.8 (-0.5) | 25.6 | +1.4 (0.6) | +0.8 (0.4) (-0.375) | +0.6 (-0.375), +0.2 |
| 0.02 | 0.8 | 4.8 (-0.5) | 27.0 | +2.8 (0.7) | +2.8 (0.7) (-0.5) | +2.0 (-0.5), +1.4 |
| 0.05 | 0.4 | 8.8 (-0.5) | 33.6 | +9.4 (1.4) | +6.8 (1.1) (-0.5) | +4.0 (-0.5), +6.6 |
| 0.1 | 0.6 | 21.4 (-0.5) | 39.6 | +15.4 (1.8) | +19.4 (1.8) (-0.5) | +12.6 (-0.5), +6.0 |
| 0.2 | 0.6 | 41.8 (-0.5) | 49.6 | +25.4 (2.1) | +39.8 (2.2) (-0.5) | +20.4 (-0.5), +10.0 |
| 0.3 | 0.6 | 56.0 (-0.5) | 55.6 | +31.4 (2.2) | +54.0 (2.2) (-0.5) | +14.2 (-0.5), +6.0 |
| 0.5 | 1.2 | 67.8 (-0.5) | 61.0 | +36.8 (2.3) | +65.8 (2.1) (-0.5) | +11.8 (-0.5), +5.4 |

**NPP, b in a0 ~ Beta(1, b)** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1000 | 1.2 | 2.4 (-0.5) | 24.6 | +0.4 (0.6) | +0.4 (0.3) (-0.5) | — |
| 300 | 1.2 | 2.4 (-0.5) | 24.4 | +0.2 (0.5) | +0.4 (0.3) (-0.5) | +0.2 (-0.375), -0.2 |
| 100 | 0.8 | 3.0 (-0.5) | 26.4 | +2.2 (0.7) | +1.0 (0.4) (-0.5) | +0.6 (-0.5), +2.0 |
| 30 | 0.6 | 5.4 (-0.5) | 28.6 | +4.4 (1.0) | +3.4 (0.8) (-0.5) | +2.4 (-0.5), +2.2 |
| 10 | 0.6 | 9.4 (-0.5) | 35.4 | +11.2 (1.5) | +7.4 (1.2) (-0.5) | +4.0 (-0.5), +6.8 |
| 5 | 0.6 | 12.0 (-0.5) | 40.6 | +16.4 (1.8) | +10.0 (1.3) (-0.5) | +3.2 (-0.375), +5.2 |
| 2 | 0.6 | 20.6 (-0.5) | 48.2 | +24.0 (2.0) | +18.6 (1.7) (-0.5) | +8.6 (-0.5), +7.6 |
| 1 | 0.8 | 27.4 (-0.5) | 54.6 | +30.4 (2.2) | +25.4 (1.9) (-0.5) | +6.8 (-0.5), +6.4 |

**RMAP, robust weight w** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1 | 1.4 | 2.4 (-0.5) | 24.8 | +0.6 (0.5) | +0.4 (0.3) (-0.125) | — |
| 0.9 | 0.8 | 2.4 (-0.375) | 25.4 | +1.2 (0.5) | +0.6 (0.3) (-0.375) | +0.8 (-0.375), +0.6 |
| 0.7 | 1.0 | 4.4 (-0.5) | 29.2 | +5.0 (1.0) | +2.4 (0.7) (-0.5) | +2.0 (-0.5), +3.8 |
| 0.5 | 0.6 | 5.0 (-0.5) | 31.2 | +7.0 (1.2) | +3.0 (0.8) (-0.5) | +0.8 (-0.375), +2.0 |
| 0.3 | 0.6 | 6.2 (-0.5) | 35.0 | +10.8 (1.4) | +4.2 (0.9) (-0.5) | +1.4 (-0.375), +3.8 |
| 0.2 | 0.6 | 7.4 (-0.5) | 36.8 | +12.6 (1.6) | +5.4 (1.0) (-0.5) | +1.4 (-0.25), +1.8 |
| 0.1 | 0.6 | 8.2 (-0.5) | 37.4 | +13.2 (1.6) | +6.2 (1.1) (-0.5) | +1.0 (-0.375), +0.6 |
| 0.05 | 0.6 | 8.4 (-0.5) | 39.0 | +14.8 (1.6) | +6.4 (1.1) (-0.5) | +0.4 (-0.25), +1.6 |

**SAM, delta in SD units (prior odds 1)** (not a monotone borrowing knob: it sets how the weight separates agreement from conflict). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.05 | 0.6 | 7.8 (-0.5) | 39.0 | +14.8 (1.7) | +5.8 (1.0) (-0.375) | — |
| 0.1 | 0.6 | 7.6 (-0.375) | 39.2 | +15.0 (1.7) | +5.8 (1.0) (-0.375) | +0.4 (+0.125), +0.2 |
| 0.15 | 0.6 | 7.6 (-0.375) | 39.8 | +15.6 (1.7) | +5.8 (1.0) (-0.375) | +0.2 (+0.25), +0.6 |
| 0.2 | 1.0 | 7.6 (-0.5) | 39.8 | +15.6 (1.7) | +5.6 (1.0) (-0.375) | +0.4 (-0.25), +0.0 |
| 0.25 | 1.0 | 8.2 (-0.375) | 41.6 | +17.4 (1.8) | +6.4 (1.1) (-0.375) | +0.8 (-0.375), +1.8 |
| 0.35 | 1.0 | 8.8 (-0.5) | 45.0 | +20.8 (1.8) | +6.8 (1.1) (-0.5) | +1.0 (-0.5), +3.4 |
| 0.5 | 1.2 | 11.0 (-0.5) | 50.4 | +26.2 (2.0) | +9.0 (1.3) (-0.5) | +2.2 (-0.25), +5.4 |

**TEST_THEN_POOL, test level alpha** (a larger value borrows less). Changes against the method's own zero-borrowing end (ttp_a1: worst type I 6.4%, power 29.8%).

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1 | 3.6 | 6.4 (+0.5) | 29.8 | +0.0 (0.0) | +0.0 (0.0) (+0) | — |
| 0.95 | 3.6 | 6.4 (+0.5) | 29.8 | +0.0 (2.9) | +0.0 (1.2) (+0) | +0.0 (+0), +0.0 |
| 0.9 | 3.6 | 6.4 (+0.5) | 38.2 | +8.4 (3.0) | +3.2 (1.3) (-0.25) | +3.2 (-0.25), +8.4 |
| 0.8 | 3.6 | 6.4 (+0.5) | 38.2 | +8.4 (3.0) | +3.2 (1.3) (-0.25) | +0.0 (+0), +0.0 |
| 0.7 | 3.6 | 6.4 (+0.5) | 38.2 | +8.4 (3.0) | +3.2 (1.3) (-0.25) | +0.0 (+0), +0.0 |
| 0.5 | 3.8 | 10.8 (-0.375) | 47.8 | +18.0 (3.0) | +8.6 (1.5) (-0.375) | +6.0 (-0.375), +9.6 |
| 0.3 | 4.0 | 17.0 (-0.375) | 55.8 | +26.0 (3.0) | +14.8 (1.8) (-0.375) | +8.0 (-0.5), +8.0 |
| 0.2 | 4.0 | 17.0 (-0.375) | 55.8 | +26.0 (3.0) | +14.8 (1.8) (-0.375) | +0.0 (+0), +0.0 |
| 0.1 | 2.8 | 27.2 (-0.5) | 59.2 | +29.4 (3.0) | +24.8 (2.1) (-0.5) | +10.2 (-0.5), +3.4 |
| 0.05 | 1.2 | 41.0 (-0.5) | 61.2 | +31.4 (3.0) | +38.6 (2.3) (-0.5) | +13.8 (-0.5), +2.0 |

**DISCOUNT_PRIOR, Weibull scale** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 5 | 1.4 | 2.2 (-0.5) | 25.2 | +1.0 (0.4) | +0.2 (0.2) (-0.125) | — |
| 3 | 1.4 | 3.0 (-0.5) | 26.6 | +2.4 (0.7) | +1.0 (0.4) (-0.375) | +0.8 (-0.375), +1.4 |
| 2 | 1.6 | 4.2 (-0.5) | 31.8 | +7.6 (1.2) | +2.2 (0.7) (-0.5) | +1.4 (-0.25), +5.2 |
| 1.5 | 1.6 | 5.6 (-0.25) | 35.8 | +11.6 (1.4) | +4.0 (0.9) (-0.25) | +2.4 (-0.25), +4.0 |
| 1 | 1.6 | 8.6 (-0.375) | 42.6 | +18.4 (1.7) | +6.8 (1.1) (-0.375) | +3.2 (-0.5), +6.8 |
| 0.7 | 2.0 | 12.2 (-0.375) | 53.4 | +29.2 (2.0) | +10.4 (1.4) (-0.375) | +3.6 (-0.375), +10.8 |
| 0.5 | 2.2 | 15.2 (-0.5) | 57.2 | +33.0 (2.1) | +13.2 (1.5) (-0.5) | +3.4 (-0.5), +3.8 |
| 0.3 | 1.8 | 21.0 (-0.5) | 61.0 | +36.8 (2.2) | +19.0 (1.8) (-0.5) | +5.8 (-0.5), +3.8 |
| 0.2 | 1.8 | 24.2 (-0.5) | 62.4 | +38.2 (2.2) | +22.2 (1.9) (-0.5) | +3.2 (-0.5), +1.4 |
| 0.135 | 1.8 | 29.0 (-0.5) | 64.6 | +40.4 (2.3) | +27.0 (2.0) (-0.5) | +4.8 (-0.5), +2.2 |

**COMMENSURATE, T (scale of the commensurability prior)** (a larger value borrows more). Changes against the method's own zero-borrowing end (commensurate_noext: worst type I 7.6%, power 28.2%).

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.3 | 1.8 | 4.2 (+0.375) | 28.6 | +0.4 (2.9) | +0.6 (0.9) (-0.25) | — |
| 1 | 1.8 | 3.2 (-0.5) | 29.4 | +1.2 (2.9) | +0.4 (1.1) (-0.5) | +0.8 (-0.5), +0.8 |
| 3 | 1.4 | 4.4 (-0.5) | 29.8 | +1.6 (2.9) | +1.6 (1.2) (-0.5) | +1.2 (-0.5), +0.4 |
| 10 | 0.8 | 5.8 (-0.5) | 32.4 | +4.2 (2.9) | +3.0 (1.3) (-0.5) | +1.4 (-0.5), +2.6 |
| 30 | 0.6 | 10.4 (-0.5) | 37.2 | +9.0 (3.0) | +7.6 (1.6) (-0.5) | +4.6 (-0.5), +4.8 |
| 100 | 0.6 | 16.8 (-0.5) | 43.4 | +15.2 (3.0) | +14.0 (1.8) (-0.5) | +6.4 (-0.5), +6.2 |

![Binary, one historical study (bank history k01), 20 current controls](curves_track_s_binary_pilot_single1_k01_20.png)


### Binary, three dissimilar historical studies (bank history k01), 20 current controls

Drifts simulated in the window: -0.5,-0.375,-0.25,-0.125,0,0.125,0.25,0.375,0.5 (SD units). Drift = the historical controls' advantage over the current controls' true value, signed in the outcome's good direction: negative drift = the history did worse, so borrowing makes the treatment look better and the type I error rises; positive drift = the history did better, so borrowing can hide a real effect. Power: effect 0.4 SD at drift 0. Decision threshold 0.975 (Bayesian posterior probability; frequentist methods one-sided 0.025). 500 replicates per cell. Rates in %, changes in percentage points, Monte Carlo SE in brackets.

Binary outcome; the SD unit is fixed at sqrt(0.30 x 0.70) = 0.458 for every history, so +-0.5 SD is +-0.23 on the rate scale and the effect 0.4 SD is +0.18. Robust MAP: tau ~ HalfNormal(0.5) on the logit scale. Commensurate prior: tau ~ Gamma(shape 1, rate 1 / (0.21 T)). NPP: a0 ~ Beta(1, b). Test-then-pool: chi-square test. SAM: pooled Beta informative part. Each history is one realised history from the history bank; results are conditional on it.

No borrowing: type I error 3.0% at its worst drift, power at drift 0 25.0%.

**Power gain at drift 0 within a type I budget.** Budget = the largest type I increase over the ladder's reference at any simulated drift. Reference: no borrowing (paired SE), or the method's own zero-borrowing end when that is a different analysis (marked *, SE from the independent-settings approximation). Each cell gives the gain, the setting, the estimated cost and where it occurs, and the setting's absolute worst type I error. The costs are estimates; the SE of a maximum is pointwise; the uncertainty of choosing a setting on the same replicates is not included (so the gains are optimistic); everything is restricted to the simulated settings and drifts. Gains measured against different references (* rows against the rest) are not a common budget: compare methods on the absolute worst type I error and power (the curves).

| method | parameter | +1 point | +2.5 points | +5 points |
|---|---|---|---|---|
| PP_FIXED | a0 | +2.2 (0.7) at 0.01 (cost +0.8 at drift -0.375; worst 3.4%) | +3.6 (0.9) at 0.02 (cost +2.0 at drift -0.375; worst 4.8%) | +3.6 (0.9) at 0.02 (cost +2.0 at drift -0.375; worst 4.8%) |
| NPP | b in a0 ~ Beta(1, b) | +1.6 (0.6) at 100 (cost +0.6 at drift -0.375; worst 3.6%) | +5.0 (1.1) at 30 (cost +2.2 at drift -0.5; worst 5.2%) | +5.0 (1.1) at 30 (cost +2.2 at drift -0.5; worst 5.2%) |
| RMAP | robust weight w | +2.0 (0.7) at 0.9 (cost +0.6 at drift -0.375; worst 3.6%) | +7.4 (1.3) at 0.7 (cost +2.2 at drift -0.375; worst 4.8%) | +14.4 (1.6) at 0.5 (cost +3.8 at drift -0.25; worst 6.6%) |
| SAM | delta in SD units (prior odds 1) | none | none | +18.6 (1.8) at 0.2 (cost +4.8 at drift -0.375; worst 7.2%) |
| TEST_THEN_POOL* | test level alpha | +0.0 (0.0) at 1 (cost +0.0 at drift +0; worst 5.8%) | +0.0 (0.0) at 1 (cost +0.0 at drift +0; worst 5.8%) | +16.8 (3.1) at 0.7 (cost +4.4 at drift -0.25; worst 6.8%) |
| DISCOUNT_PRIOR | Weibull scale | +2.2 (0.8) at 3 (cost +1.0 at drift -0.375; worst 3.4%) | +6.0 (1.1) at 2 (cost +2.2 at drift -0.375; worst 4.2%) | +13.4 (1.6) at 1.5 (cost +3.0 at drift -0.25; worst 5.0%) |
| COMMENSURATE* | T (scale of the commensurability prior) | +1.0 (2.9) at 3 (cost +1.0 at drift -0.5; worst 4.2%) | +3.0 (2.9) at 10 (cost +2.4 at drift -0.5; worst 5.6%) | +3.0 (2.9) at 10 (cost +2.4 at drift -0.5; worst 5.6%) |

Every ladder, including the secondary ones (prior odds, trim, vague part), is in the CSV next to this report.

**PP_FIXED, a0** (a larger value borrows more). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0 | 0.2 | 3.0 (-0.5) | 25.0 | +0.0 (0.0) | +0.0 (0.0) (+0) | — |
| 0.002 | 0.2 | 3.2 (-0.5) | 25.2 | +0.2 (0.5) | +0.4 (0.3) (-0.375) | +0.4 (-0.375), +0.2 |
| 0.005 | 0.2 | 3.2 (-0.5) | 25.8 | +0.8 (0.6) | +0.6 (0.3) (-0.375) | +0.2 (-0.375), +0.6 |
| 0.01 | 0.2 | 3.4 (-0.5) | 27.2 | +2.2 (0.7) | +0.8 (0.4) (-0.375) | +0.2 (-0.5), +1.4 |
| 0.02 | 0.4 | 4.8 (-0.5) | 28.6 | +3.6 (0.9) | +2.0 (0.6) (-0.375) | +1.4 (-0.5), +1.4 |
| 0.05 | 0.2 | 9.2 (-0.5) | 33.0 | +8.0 (1.4) | +6.2 (1.1) (-0.5) | +4.4 (-0.5), +4.4 |
| 0.1 | 0.6 | 21.2 (-0.5) | 42.0 | +17.0 (1.8) | +18.2 (1.7) (-0.5) | +12.0 (-0.5), +9.0 |
| 0.2 | 0.8 | 42.4 (-0.5) | 49.2 | +24.2 (2.1) | +39.4 (2.2) (-0.5) | +21.2 (-0.5), +7.2 |
| 0.3 | 1.0 | 55.4 (-0.5) | 55.0 | +30.0 (2.2) | +52.4 (2.2) (-0.5) | +13.0 (-0.5), +5.8 |
| 0.5 | 1.0 | 69.0 (-0.5) | 60.8 | +35.8 (2.3) | +66.0 (2.1) (-0.5) | +13.6 (-0.5), +5.8 |

**NPP, b in a0 ~ Beta(1, b)** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1000 | 0.2 | 3.0 (-0.5) | 25.4 | +0.4 (0.6) | +0.4 (0.4) (-0.375) | — |
| 300 | 0.2 | 3.2 (-0.5) | 25.8 | +0.8 (0.5) | +0.4 (0.3) (-0.375) | +0.2 (-0.5), +0.4 |
| 100 | 0.2 | 3.6 (-0.5) | 26.6 | +1.6 (0.6) | +0.6 (0.3) (-0.375) | +0.4 (-0.5), +0.8 |
| 30 | 0.2 | 5.2 (-0.5) | 30.0 | +5.0 (1.1) | +2.2 (0.7) (-0.5) | +1.6 (-0.5), +3.4 |
| 10 | 0.4 | 9.2 (-0.5) | 34.6 | +9.6 (1.5) | +6.2 (1.1) (-0.5) | +4.0 (-0.5), +4.6 |
| 5 | 0.6 | 13.0 (-0.5) | 42.8 | +17.8 (1.9) | +10.0 (1.3) (-0.5) | +3.8 (-0.5), +8.2 |
| 2 | 0.8 | 21.0 (-0.5) | 48.2 | +23.2 (2.1) | +18.0 (1.7) (-0.5) | +8.0 (-0.5), +5.4 |
| 1 | 0.8 | 27.4 (-0.5) | 53.6 | +28.6 (2.2) | +24.4 (1.9) (-0.5) | +6.6 (-0.375), +5.4 |

**RMAP, robust weight w** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1 | 0.2 | 3.0 (-0.5) | 24.8 | -0.2 (0.4) | +0.4 (0.3) (+0.25) | — |
| 0.9 | 0.4 | 3.6 (-0.5) | 27.0 | +2.0 (0.7) | +0.6 (0.3) (-0.375) | +0.6 (-0.375), +2.2 |
| 0.7 | 0.6 | 4.8 (-0.5) | 32.4 | +7.4 (1.3) | +2.2 (0.7) (-0.375) | +1.6 (-0.375), +5.4 |
| 0.5 | 0.6 | 6.6 (-0.5) | 39.4 | +14.4 (1.6) | +3.8 (0.9) (-0.25) | +2.0 (-0.25), +7.0 |
| 0.3 | 0.6 | 8.2 (-0.5) | 44.0 | +19.0 (1.8) | +5.4 (1.0) (-0.375) | +1.8 (-0.375), +4.6 |
| 0.2 | 0.6 | 9.6 (-0.5) | 45.8 | +20.8 (1.9) | +7.0 (1.1) (-0.375) | +1.6 (-0.375), +1.8 |
| 0.1 | 1.0 | 13.8 (-0.5) | 48.6 | +23.6 (2.0) | +10.8 (1.4) (-0.5) | +4.2 (-0.5), +2.8 |
| 0.05 | 1.0 | 16.0 (-0.5) | 49.6 | +24.6 (2.0) | +13.0 (1.5) (-0.5) | +2.2 (-0.5), +1.0 |

**SAM, delta in SD units (prior odds 1)** (not a monotone borrowing knob: it sets how the weight separates agreement from conflict). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.05 | 0.8 | 6.8 (-0.5) | 42.8 | +17.8 (1.8) | +4.8 (1.0) (-0.375) | — |
| 0.1 | 0.8 | 6.8 (-0.5) | 42.0 | +17.0 (1.8) | +4.4 (0.9) (-0.375) | +0.2 (-0.125), -0.8 |
| 0.15 | 0.8 | 6.8 (-0.5) | 42.2 | +17.2 (1.8) | +4.8 (1.0) (-0.375) | +0.4 (-0.375), +0.2 |
| 0.2 | 0.8 | 7.2 (-0.5) | 43.6 | +18.6 (1.8) | +4.8 (1.0) (-0.375) | +0.4 (-0.125), +1.4 |
| 0.25 | 0.8 | 7.2 (-0.5) | 45.4 | +20.4 (1.8) | +5.6 (1.0) (-0.375) | +0.8 (-0.375), +1.8 |
| 0.35 | 0.8 | 7.6 (-0.375) | 48.0 | +23.0 (1.9) | +6.4 (1.1) (-0.25) | +1.2 (-0.25), +2.6 |
| 0.5 | 1.0 | 9.6 (-0.375) | 52.4 | +27.4 (2.1) | +8.2 (1.2) (-0.375) | +2.0 (-0.375), +4.4 |

**TEST_THEN_POOL, test level alpha** (a larger value borrows less). Changes against the method's own zero-borrowing end (ttp_a1: worst type I 5.8%, power 32.2%).

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 1 | 2.2 | 5.8 (+0.5) | 32.2 | +0.0 (0.0) | +0.0 (0.0) (+0) | — |
| 0.95 | 2.2 | 5.8 (+0.5) | 32.2 | +0.0 (3.0) | +0.0 (0.9) (+0) | +0.0 (+0), +0.0 |
| 0.9 | 2.2 | 5.8 (+0.5) | 32.2 | +0.0 (3.0) | +0.0 (0.9) (+0) | +0.0 (+0), +0.0 |
| 0.8 | 2.2 | 5.8 (-0.375) | 44.0 | +11.8 (3.0) | +3.2 (1.2) (-0.25) | +3.2 (-0.25), +11.8 |
| 0.7 | 2.6 | 6.8 (-0.25) | 49.0 | +16.8 (3.1) | +4.4 (1.3) (-0.25) | +1.2 (-0.25), +5.0 |
| 0.5 | 2.8 | 12.4 (-0.375) | 60.0 | +27.8 (3.0) | +9.8 (1.6) (-0.375) | +6.4 (-0.375), +11.0 |
| 0.3 | 2.8 | 12.4 (-0.375) | 60.0 | +27.8 (3.0) | +9.8 (1.6) (-0.375) | +0.0 (+0), +0.0 |
| 0.2 | 2.8 | 20.2 (-0.375) | 64.6 | +32.4 (3.0) | +17.6 (1.9) (-0.375) | +7.8 (-0.375), +4.6 |
| 0.1 | 1.6 | 28.6 (-0.375) | 62.8 | +30.6 (3.0) | +26.0 (2.1) (-0.375) | +10.4 (-0.5), -1.8 |
| 0.05 | 1.0 | 28.6 (-0.375) | 61.4 | +29.2 (3.0) | +26.0 (2.1) (-0.375) | +0.0 (-0.375), -1.4 |

**DISCOUNT_PRIOR, Weibull scale** (a larger value borrows less). Changes against no borrowing.

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 5 | 0.2 | 3.0 (-0.5) | 25.6 | +0.6 (0.5) | +0.6 (0.3) (-0.375) | — |
| 3 | 0.4 | 3.4 (-0.5) | 27.2 | +2.2 (0.8) | +1.0 (0.4) (-0.375) | +0.4 (-0.5), +1.6 |
| 2 | 0.2 | 4.2 (-0.5) | 31.0 | +6.0 (1.1) | +2.2 (0.7) (-0.375) | +1.6 (-0.25), +3.8 |
| 1.5 | 0.4 | 5.0 (-0.5) | 38.4 | +13.4 (1.6) | +3.0 (0.8) (-0.25) | +1.2 (-0.25), +7.4 |
| 1 | 0.8 | 7.8 (-0.375) | 48.0 | +23.0 (1.9) | +6.4 (1.1) (-0.25) | +3.4 (-0.375), +9.6 |
| 0.7 | 1.0 | 10.4 (-0.375) | 54.6 | +29.6 (2.1) | +9.0 (1.3) (-0.375) | +2.6 (-0.375), +6.6 |
| 0.5 | 1.0 | 13.4 (-0.375) | 57.8 | +32.8 (2.2) | +12.0 (1.5) (-0.375) | +3.2 (-0.5), +3.2 |
| 0.3 | 1.0 | 20.2 (-0.375) | 62.2 | +37.2 (2.3) | +18.8 (1.7) (-0.375) | +6.8 (-0.375), +4.4 |
| 0.2 | 1.4 | 23.4 (-0.375) | 63.2 | +38.2 (2.3) | +22.0 (1.9) (-0.375) | +5.4 (-0.5), +1.0 |
| 0.135 | 1.4 | 29.6 (-0.375) | 63.8 | +38.8 (2.3) | +28.2 (2.0) (-0.375) | +6.8 (-0.5), +0.6 |

**COMMENSURATE, T (scale of the commensurability prior)** (a larger value borrows more). Changes against the method's own zero-borrowing end (commensurate_noext: worst type I 7.0%, power 29.8%).

| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) | step from previous: largest type I change (drift), power change |
|---|---|---|---|---|---|---|
| 0.3 | 1.6 | 3.4 (+0.375) | 29.2 | -0.6 (2.9) | +0.4 (1.0) (-0.25) | — |
| 1 | 1.4 | 3.4 (-0.5) | 29.2 | -0.6 (2.9) | +0.4 (0.9) (-0.125) | +0.4 (-0.125), +0.0 |
| 3 | 0.8 | 4.2 (-0.5) | 30.8 | +1.0 (2.9) | +1.0 (1.2) (-0.5) | +0.8 (-0.5), +1.6 |
| 10 | 0.6 | 5.6 (-0.5) | 32.8 | +3.0 (2.9) | +2.4 (1.3) (-0.5) | +1.4 (-0.5), +2.0 |
| 30 | 0.6 | 10.0 (-0.5) | 38.6 | +8.8 (3.0) | +6.8 (1.6) (-0.5) | +4.4 (-0.5), +5.8 |
| 100 | 0.6 | 16.8 (-0.5) | 45.2 | +15.4 (3.0) | +13.6 (1.8) (-0.5) | +6.8 (-0.5), +6.6 |

![Binary, three dissimilar historical studies (bank history k01), 20 current controls](curves_track_s_binary_pilot_hetero3_k01_20.png)

