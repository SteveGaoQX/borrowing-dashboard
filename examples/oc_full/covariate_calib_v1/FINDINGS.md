# Covariate methods at the matched-type-I criterion: PSCL and PS_SAM

Two runs on Rockfish, both with 2,000 replicates per cell and 0 failed fits.
- 2026-10-28: the first comparison, 80 tasks (job 32637037) and its validation (job 32638380). PS_SAM had only the
  likelihood-ratio weight then, and no PS_SAM setting met the cap.
- 2026-10-29 (Steve: "开放并重跑", open PS_SAM's prior odds as for SAM and rerun): the same grid with the same seeds, plus
  PS_SAM's prior-odds ladder and finer PSCL steps, 200 tasks (jobs 32666731 and 32670348, the longest 65 min), and its
  validation (job 32673814, 40 tasks, the longest 13.5 min). Every one of the 1,360 rows of the first run is reproduced
  exactly (50,320 fields). The files below are this second run's.

Files here: `oc_summary.csv` (3,520 rows: scenario x setting) and the calibration files, each the same criterion on a
different set of settings:
- `calibration.csv`: every setting;
- `calibration_without_odds.csv`: PS_SAM without prior odds (as on 2026-10-28; PSCL now with its finer steps);
- `calibration_ps_sam_delta_only.csv` and `calibration_ps_sam_odds_default.csv`: PS_SAM with its default trim and
  vague component, moving delta only or delta and the odds;
- `calibration_cap0.1.csv`: a cap of 10%, not validated;
- `low_odds/`: continuous PS_SAM with the default trim and vague component at prior odds 0.003-0.0001 (2026-11-28,
  section "Prior odds below 0.01" below).

`validation.csv` and `validation_pairs.csv` hold the chosen settings rerun on fresh current-trial data. In the calibration
files the gain over no borrowing is the difference of the all-replicate rates and its SE the paired SE over the
replicates both methods decided (one fewer for continuous PSCL); in `validation.csv` both are computed from the saved
decisions.

Code: `scripts/calibrate_oc_covariate.py` (design, tasks, collection; the selection is `scripts/calibrate_oc.py`, the
same as for the summary-level methods) and `engines/exec/simulate_participant_level.R` (every fit through the platform
dispatcher `run_configuration`). PS_SAM's prior odds: register PS_SAM 1.1, `engines/R/24_engine_ps_sam.R`. Reproduce
from the checkout root on Rockfish:

    sbatch --time=02:30:00 --array=0-199 --export=ALL,SCRIPT=scripts/calibrate_oc_covariate.py,OUT_DIR=<dir>,REPS=2000 rockfish/oc_ps_sam.slurm
    .venv/bin/python scripts/calibrate_oc_covariate.py collect <dir>
    sbatch --time=02:00:00 --array=0-39 --export=ALL,SCRIPT=scripts/calibrate_oc_covariate.py,MODE=validate,OUT_DIR=<dir2>,REPS=2000 rockfish/oc_ps_sam.slurm
    .venv/bin/python scripts/calibrate_oc_covariate.py collect-validation <dir2>

## Criterion and why this comparison is separate

Steve (2026-10-27): compare methods at a matched type I error by tuning their hyperparameters ("非常重要"); criterion
"漂移±0.5内≤5%": with the history fixed, the largest type I error over the drifts -0.5, -0.375, ..., +0.5 SD must be at
most 0.05, and among the settings that meet it the one with the highest power at drift 0 (effect 0.4 SD) is chosen. The
decision threshold stays 0.975 for every method; only hyperparameters move. This is the criterion already applied to the
summary-level continuous methods (`docs/design/OC_CONTINUOUS.md` section 9). Steve also decided that the covariate
methods (PSCL, PS_SAM) are compared only with each other, so they have their own grid here.

## Design

- **Fixed histories.** One realised sample of 300 external controls per endpoint, drawn once with
  `dynborrow.sim.participants` (seeds 4101 / 4102 binary, 4201 / 4202 continuous), in two versions: covariates distributed
  as in the current trial ("balanced") or shifted 0.5 SD ("imbalanced"). Every replicate draws only the current trial
  (100 treated, 50 controls) and appends the same 300 external controls.
- **Drift is measured from what the history shows**, as in the continuous grid, where drift is measured from the observed
  historical mean. With covariates, the anchor is the outcome model's intercept refitted on the history with the true
  slopes (continuous: the mean of y - beta'x; binary: the maximum-likelihood intercept with beta'x as offset), averaged
  over the current trial's covariate distribution. This removes the covariate composition of the history with the known
  outcome model, so the anchor does not depend on any method's adjustment (an "oracle-standardized realised-history
  anchor"; design review round 1 compared it with the raw and the PS-weighted history mean). Drift s: the history is
  better than the true current-control mean or rate by s SDs; the current trial's intercept moves, the history does not.
- **SD unit.** Continuous: the marginal SD of the current-control outcome, 7.11. Binary: sqrt(p(1 - p)) at the anchor,
  0.48, so +-0.5 SD is about +-0.24 on the rate scale (control rate 0.13 to 0.62). Power: effect 0.4 SD (continuous
  2.84; binary risk difference 0.193).

| history | n | observed mean (SD) | anchor | SD unit |
|---|---|---|---|---|
| binary, balanced | 300 | 0.373 (0.484) | 0.373 | 0.484 |
| binary, imbalanced | 300 | 0.410 (0.493) | 0.370 | 0.483 |
| continuous, balanced | 300 | 22.23 (6.76) | 22.15 | 7.11 |
| continuous, imbalanced | 300 | 22.71 (7.08) | 21.84 | 7.11 |

The imbalanced histories look better than the current trial in their raw mean (0.410, 22.71) only because of their
covariates; the anchors (0.370, 21.84) show what they imply for the current trial's patients.

- **Ladders** (every setting on the same replicates; common random numbers across drifts and histories):

| method | hyperparameters | values |
|---|---|---|
| PSCL | total_borrow A (external patients' worth of information) | 0, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 30, 40, 50, 75, 100 (allocation distance, 5 strata; 3, 4, 6-9 added 2026-10-29) |
| PS_SAM | delta, in SDs (likelihood-ratio weight) | 0.05, 0.1, 0.15, 0.2, 0.25, 0.35, 0.5 |
| PS_SAM, prior odds (2026-10-29) | delta, in SDs x prior odds of no conflict (PPR weight 1 / (1 + R / odds)) | delta 0.1, 0.2, 0.35, 0.5 x odds 0.3, 0.1, 0.03, 0.01 (the summary-level SAM grid) |
| | trim | [0.1, 0.9] (default), [0.01, 0.99] |
| | vague component (continuous) | the plan's N(0, (100 SD)^2) (default); unit-information N(raw history mean, history SD^2) ("_ui") |

  The "_ui" component is centred on the unadjusted history, so that procedure is close to, not equal to, no borrowing
  when its weight vanishes; binary keeps Beta(1, 1). The prior-odds settings are crossed with both trims and (continuous)
  both vague components. Per history PS_SAM has 46 (binary) or 92 (continuous) settings and PSCL 17: a larger search
  makes the chosen power more optimistic, which is what the validation on fresh data is for.
- **Decisions.** Bayesian methods: P(effect > 0) > 0.975 (binary from 20,000 posterior draws, continuous exact). PSCL is
  frequentist: the same one-sided rule in Wald form, the lower bound of its 95% Wald interval above 0.
- **Every replicate counts.** A replicate without a decision counts as "not rejected", as a trial that cannot compute its
  test cannot claim success. It happened only for continuous PSCL: in replicate 1835 one of the five strata (cut at the
  current controls' PS quintiles) holds a single treated patient, whose SD is undefined, so PSCL has no standard error.
  That is 1 of 2,000 replicates in every continuous PSCL cell (340 of the 680,000 continuous PSCL fits of the 2026-10-29
  grid; 10 in the validation). Rates
  over the decided replicates only are kept as `rejection_rate_fitted`.
- **Provenance.** 129 tasks of the 2026-10-29 grid started while the register YAML and two test files had uncommitted
  edits (`bc7ff4c+dirty`); the simulation reads neither. 64 of them are in the families of the first run and reproduce
  it exactly; the other 65 (the odds families) have no earlier counterpart and ran the same code revision. The
  collector accepts this one revision label, for this incident, and refuses any other dirty result.
- **Validation.** The settings chosen were rerun on fresh current-trial data (replicate seeds + 500,000), all nine
  drifts and the power scenario, with every replicate's decision saved. The reported powers are then not the ones used to choose, and
  the PSCL - PS_SAM power difference has a paired Monte Carlo SE.
- **Monte Carlo SE:** 0.0049 at a 5% type I error, 0.011 at power 0.6.

## Result with PS_SAM's prior odds (2026-10-29): the comparison at the cap of 5%

Type I errors to 4 decimals (each a count out of 2,000); the drift of the largest one in brackets.

| history | method | setting chosen | largest type I, calibration | on fresh data (drift) | power at drift 0, fresh data | gain over no borrowing, fresh data (paired SE) |
|---|---|---|---|---|---|---|
| binary, balanced | no borrowing | - | 0.0300 | 0.0320 (-0.5) | 0.613 | - |
| | PSCL | A = 8 | 0.0500 | 0.0695 (-0.5) | 0.685 | +0.073 (0.007) |
| | PS_SAM | delta 0.2 SD, default trim, odds 0.3 | 0.0495 | 0.0555 (-0.25) | 0.724 | +0.111 (0.007) |
| binary, imbalanced | no borrowing | - | 0.0325 | 0.0315 (-0.5) | 0.609 | - |
| | PSCL | A = 6 | 0.0475 | 0.0575 (-0.5) | 0.671 | +0.062 (0.006) |
| | PS_SAM | delta 0.2 SD, wide trim, odds 0.3 | 0.0495 | 0.0530 (-0.25) | 0.731 | +0.122 (0.007) |
| continuous, balanced | no borrowing | - | 0.0225 | 0.0280 (-0.5) | 0.662 | - |
| | PSCL | A = 6 | 0.0490 | 0.0500 (-0.5) | 0.717 | +0.055 (0.007) |
| | PS_SAM | delta 0.1 SD, wide trim, "_ui", odds 0.3 | 0.0495 | 0.0555 (-0.25) | 0.766 | +0.104 (0.007) |
| continuous, imbalanced | no borrowing | - | 0.0225 | 0.0280 (-0.5) | 0.662 | - |
| | PSCL | A = 5 | 0.0435 | 0.0470 (-0.5) | 0.693 | +0.031 (0.006) |
| | PS_SAM | delta 0.1 SD, wide trim, "_ui", odds 0.3 | 0.0465 | 0.0520 (-0.25) | 0.759 | +0.097 (0.007) |

Paired power difference PSCL minus PS_SAM on fresh data: -0.038, -0.060, -0.049, -0.066 (SE 0.007 each).

**PS_SAM with its default trim and vague component** (`calibration_ps_sam_odds_default.csv`): with delta and the odds
only, binary meets the cap (delta 0.2 SD, odds 0.3: 0.0495, fresh 0.0555; delta 0.5 SD, odds 0.01: 0.0490, fresh
0.0550), continuous does not (lowest 0.0785 and 0.0685 at delta 0.1 SD, odds 0.01; fresh 0.0795 and 0.0685).

**The ladders** (largest type I error over the nine drifts / power at drift 0, calibration run):

| history | PSCL A = 2 / 3 / 4 / 5 / 6 / 7 / 8 / 9 / 10 |
|---|---|
| binary, balanced | 0.029 / 0.031 / 0.036 / 0.040 / 0.045 / 0.0475 / 0.050 / 0.0545 / 0.066 |
| binary, imbalanced | 0.0335 / 0.037 / 0.0375 / 0.042 / 0.0475 / 0.052 / 0.059 / 0.0655 / 0.0745 |
| continuous, balanced | 0.030 / 0.0345 / 0.041 / 0.046 / 0.049 / 0.056 / 0.066 / 0.072 / 0.076 |
| continuous, imbalanced | 0.028 / 0.0325 / 0.0385 / 0.0435 / 0.0505 / 0.057 / 0.0635 / 0.069 / 0.0775 |

| history | PS_SAM settings meeting the cap: without odds / with odds (any trim, vague component) / with odds, default trim and vague component | lowest largest type I with odds |
|---|---|---|
| binary, balanced | 0 of 14 / 19 of 32 / 10 of 16 | 0.0305 |
| binary, imbalanced | 0 of 14 / 22 of 32 / 12 of 16 | 0.0335 |
| continuous, balanced | 0 of 28 / 18 of 64 / 0 of 16 | 0.0280 ("_ui") |
| continuous, imbalanced | 0 of 28 / 18 of 64 / 0 of 16 | 0.0255 ("_ui") |

## Prior odds below 0.01, continuous, default trim and vague component (2026-11-28)

Continuous PS_SAM with trim [0.1, 0.9] and the plan's N(0, 711^2) vague component, delta 0.1, 0.2, 0.35, 0.5 SD x prior
odds 0.003, 0.001, 0.0003, 0.0001, on the same two histories, drifts, effect and 2,000 replicates; once on this grid's
calibration seeds and once on the validation seeds (+500,000). Driver `scripts/calibrate_oc_covariate_low_odds.py`
(40 array tasks on Harvard FASRC Cannon, job 64604076, commit 4fb5863; `low_odds/cannon_setup.sh`, `cannon.slurm`),
R 4.5.1, SAMprior 3.0.0, RBesT 1.12.0, MatchIt 4.8.1. On the calibration seeds no_borrow gives the committed numbers of
`oc_summary.csv` (largest relative difference 1.5e-6, the 6-digit rounding), so the replicates are the same.
Files in `low_odds/`: `oc_summary_low_odds.csv` (the new calibration rows), `calibration_ps_sam_odds_low.csv` (the
criterion over the default-trim / plan-vague ladder: delta only, odds 0.3-0.01 and these odds, 39 settings) and
`validation_low_odds.csv` (every new setting on the validation seeds).

| history | chosen (calibration) | largest type I, calibration (drift) | fresh | power at drift 0 | fresh | gain over no borrowing, fresh (paired SE) | settings meeting the cap |
|---|---|---|---|---|---|---|---|
| continuous, balanced | delta 0.1 SD, odds 0.003 | 0.0490 (-0.125) | 0.0530 | 0.7565 | 0.7575 | +0.096 (0.007) | 9 of 39 |
| continuous, imbalanced | delta 0.1 SD, odds 0.003 | 0.0440 (-0.125) | 0.0485 | 0.7325 | 0.7405 | +0.079 (0.006) | 9 of 39 |

The 9 qualifying settings per history are all among the new odds: delta 0.1 SD at 0.003-0.0001, delta 0.2 SD at
0.001-0.0001, delta 0.35 SD at 0.0003-0.0001. The largest type I error falls with the odds at every delta (balanced,
delta 0.1 SD: 0.0785 at odds 0.01, 0.0490 at 0.003, 0.0350 at 0.001, 0.0235 at 0.0001) and so does the power (0.8185,
0.7565, 0.7005, 0.6600; no borrowing 0.656). On the fresh seeds
the chosen setting is at 0.0530 (balanced) and 0.0485 (imbalanced), MC SE 0.005. With the default trim and vague
component, continuous PS_SAM therefore meets the cap at odds 0.003, with a power 0.010 (balanced) and 0.026 (imbalanced)
below the setting chosen over all trims and vague components (wide trim, "_ui", odds 0.3: 0.7665 and 0.7585).

## Findings (2026-10-29)

1. **With its prior odds open, PS_SAM meets the cap in calibration on all four histories, and its chosen setting has
   more power than PSCL's chosen setting.** The choice
   is odds 0.3 with delta 0.1-0.2 SD (default trim on the binary balanced history, the wide trim [0.01, 0.99] elsewhere;
   on continuous data with the unit-information vague component). On fresh data its power is 0.038-0.066 above PSCL's
   (paired SE 0.007), and its gain over no borrowing +0.10 to +0.12 against PSCL's +0.03 to +0.07. This compares the
   settings each method's calibration chose; it is not a comparison at a type I error confirmed at or below 0.05 (finding
   2).
2. **On fresh data PS_SAM's chosen settings are above 0.05 in all four histories, PSCL's in the two binary ones.** Fresh
   largest type I errors: PS_SAM 0.0555, 0.0530, 0.0555, 0.0520; PSCL 0.0695, 0.0575 (binary), 0.0500, 0.0470
   (continuous); MC SE about 0.005. Each choice is the most powerful setting at or just under the cap in the calibration
   run, and the fresh maximum over nine drifts is itself an upward-biased estimate; either may contribute, but one
   calibration / validation pair does not show how much. PSCL A = 8 on binary balanced (0.0500 in calibration, 0.0695
   fresh) is the largest jump. The two methods' type I curves cross over the drifts (binary balanced,
   drift -0.25: PS_SAM 0.0495, PSCL 0.0375 in calibration), so a lower or higher maximum does not explain the power
   difference by itself. The comparison is between these two tuning procedures (PS_SAM searched 46 or 92 settings,
   PSCL 17).
3. **Without the odds, nothing changes from 2026-10-28:** no PS_SAM setting meets the cap (lowest 0.059-0.078), because
   the likelihood-ratio weight tends to 1/2 as delta -> 0. With odds 0.3 the limit is 0.3 / 1.3 = 0.23, low enough.
4. **On continuous data, within the tested ladder, the plan's flat vague component blocks the odds.** With the default trim and N(0, 711^2), even
   odds 0.01 leave 0.0685-0.0785: after the update the posterior gives the weight back to the history, as found on
   2026-10-28 (design review: the posterior odds are the prior odds times the ratio of the two components' predictive
   densities, large when the vague component is very wide). Odds below 0.01: see "Prior odds below 0.01". With the unit-information
   component centred on the history ("_ui"), 18 of 32 odds settings per continuous history qualify. Binary (Beta(1, 1))
   qualifies with the default trim and vague component.
5. **PSCL's finer steps move its choice from A = 5 to A = 6-8 in three histories** (continuous imbalanced stays at
   A = 5; gain in calibration +0.026 to +0.071 instead of +0.026
   to +0.050), and those choices are the ones that overshoot on fresh binary data (finding 2).
6. **Sensitivity, cap 10%** (`calibration_cap0.1.csv`, not validated): PSCL A = 10 (largest type I 0.066-0.0775, gain
   +0.07 to +0.10), PS_SAM with wide trim (0.091-0.097, gain +0.19 to +0.21); as at 5%, the two chosen settings have
   different type I errors, so the gains are not at an equal error.

## Before the prior odds (2026-10-28), unchanged

The first run's choices reproduce exactly in `calibration_without_odds.csv`, except that PSCL now has the finer steps.
Its findings still hold for PS_SAM without prior odds:

### Result of 2026-10-28 (PSCL A in {0, 2, 5, 10, ...} only)

Type I errors to 4 decimals (each is a count out of 2,000); the drift where the largest one occurs in brackets.

| history | method | setting chosen | largest type I, calibration (drift) | validation (drift) | power at drift 0, validation | gain over no borrowing, validation (paired SE) |
|---|---|---|---|---|---|---|
| binary, balanced | no borrowing | - | 0.0300 (-0.375) | 0.0320 (-0.5) | 0.613 | - |
| | PSCL | A = 5 | 0.0400 (-0.375) | 0.0505 (-0.5) | 0.657 | +0.044 (0.006) |
| | PS_SAM | none meets the cap; least inflated: delta 0.1 SD, default trim | 0.0705 (-0.25) | 0.0765 (-0.25) | 0.758 | +0.146 (0.008) |
| binary, imbalanced | no borrowing | - | 0.0325 (-0.375) | 0.0315 (-0.5) | 0.609 | - |
| | PSCL | A = 5 | 0.0420 (-0.375) | 0.0520 (-0.5) | 0.660 | +0.051 (0.006) |
| | PS_SAM | none; least inflated: delta 0.15 SD, default trim | 0.0590 (-0.25) | 0.0640 (-0.125) | 0.760 | +0.151 (0.008) |
| continuous, balanced | no borrowing | - | 0.0225 (-0.5) | 0.0280 (-0.5) | 0.662 | - |
| | PSCL | A = 5 | 0.0460 (-0.5) | 0.0440 (-0.5) | 0.705 | +0.043 (0.007) |
| | PS_SAM | none; least inflated: delta 0.1 SD, default trim, "_ui" | 0.0775 (-0.125) | 0.0810 (-0.25) | 0.815 | +0.152 (0.008) |
| | PS_SAM, delta only | none; least inflated: delta 0.25 SD | 0.2775 (-0.25) | 0.2920 (-0.25) | 0.897 | +0.235 (0.010) |
| continuous, imbalanced | no borrowing | - | 0.0225 (-0.5) | 0.0280 (-0.5) | 0.662 | - |
| | PSCL | A = 5 | 0.0435 (-0.5) | 0.0470 (-0.5) | 0.693 | +0.030 (0.006) |
| | PS_SAM | none; least inflated: delta 0.15 SD, default trim, "_ui" | 0.0685 (-0.125) | 0.0695 (-0.125) | 0.799 | +0.138 (0.008) |
| | PS_SAM, delta only | none; least inflated: delta 0.25 SD | 0.2160 (-0.25) | 0.2210 (-0.25) | 0.894 | +0.232 (0.010) |

Paired power difference PSCL (A = 5) minus PS_SAM (least inflated), validation: -0.102, -0.100, -0.110, -0.107 (SE
0.007-0.008); against PS_SAM delta only (continuous): -0.193, -0.202. These PS_SAM settings exceed the cap, so these
differences are not a comparison at a matched type I error. The "validation" columns use fresh current-trial data; the
engines' posterior-draw seed is still the replicate number (it matters only for the binary Bayesian decisions, which use
20,000 draws).

**The whole ladder** (largest type I error over the nine drifts, calibration run):

| history | PSCL A = 0 / 2 / 5 / 10 / 20 / 50 / 100 | PS_SAM, lowest over delta: default trim / wide trim / "_ui" default trim / "_ui" wide trim |
|---|---|---|
| binary, balanced | 0.045 / 0.029 / 0.040 / 0.066 / 0.143 / 0.453 / 0.777 | 0.070 / 0.077 / - / - |
| binary, imbalanced | 0.043 / 0.034 / 0.042 / 0.074 / 0.157 / 0.462 / 0.753 | 0.059 / 0.070 / - / - |
| continuous, balanced | 0.027 / 0.030 / 0.046 / 0.076 / 0.172 / 0.531 / 0.841 | 0.278 / 0.302 / 0.077 / 0.084 |
| continuous, imbalanced | 0.025 / 0.028 / 0.043 / 0.077 / 0.153 / 0.478 / 0.783 | 0.216 / 0.243 / 0.069 / 0.075 |

### Findings of 2026-10-28

1. **PSCL meets the cap only by borrowing very little.** In every history the choice is A = 5, five external patients'
   worth of the 300; A = 10 already reaches 0.0660-0.0775. The power gain is +0.03 to +0.05 (validation +0.044, +0.051,
   +0.043, +0.030). A = 5 met the criterion in the calibration run; on fresh data the binary estimates slightly exceed
   0.05 (0.0505, 0.0520), by less than one pointwise MC SE (0.005), which neither shows a true exceedance nor confirms
   control. A = 2 had a margin in the calibration run (0.028-0.034 across the four histories; not validated). This
   matches the summary-level methods, which all meet the cap only near no borrowing (`docs/design/OC_CONTINUOUS.md`
   section 9).
2. **PS_SAM meets the cap with no tested setting.** Its least inflated settings reach 0.059-0.078 (validation
   0.064-0.081), at drifts of -0.125 to -0.25 SD, and making delta smaller did not lower the observed maximum (binary
   balanced 0.0735 at delta 0.05 SD against 0.0705 at 0.1 SD; continuous balanced "_ui" 0.0795 against 0.0775; nothing
   below 0.05 SD was tried). One reason, as for SAM on summary data: as delta -> 0 the likelihood-ratio weight tends to
   1/2 whatever the data (at drift 0 its mean is 0.43-0.45 for delta 0.05-0.1 SD), so a small delta does not approach no
   borrowing; with a conflict the weight can still fall well below 1/2 (mean 0.09-0.45 across the drifts at those
   deltas). The platform exposes only delta, trim and the vague component for PS_SAM; whether SAMprior's
   posterior-probability rule with prior odds would meet the cap was not tested here. For summary-level SAM, Steve opened
   the prior odds the same day (SAM 1.2, continuous): its weight then tends to odds / (1 + odds) as delta -> 0, and with
   odds 0.1 it meets the cap on every history (`docs/design/OC_CONTINUOUS.md` section 9). PS_SAM's engine does not take
   prior odds yet.
3. **On continuous data, PS_SAM's defaults are far from the cap** (best delta with default trim and vague component:
   0.216-0.278 in calibration, 0.221-0.292 in validation; over all deltas up to 0.367). Two mechanisms contribute; this
   grid does not split them additively. (a) The plan's flat vague component N(0, 711^2) explains the data poorly, so the
   posterior gives the weight back to the history: continuous balanced, delta 0.1 SD, drift -0.25, mean prior weight
   0.27, posterior weight of the informative part 0.90, rejection 0.325; with the unit-information component centred on
   the history ("_ui", which changes location and scale together) 0.39 and 0.075. (b) The default trim leaves residual
   imbalance (mean largest |SMD| after weighting 0.23 under the imbalanced history, 0.04 with [0.01, 0.99]), with bias
   (continuous imbalanced, drift 0, delta 0.25 SD: effect bias 0.264 against 0.029) and too narrow intervals: type I at
   drift 0 is 0.060-0.070 with the default trim against 0.033-0.037 with [0.01, 0.99] (plan's vague component).
4. **Balanced vs imbalanced history: similar numbers for these histories** (PSCL 0.0400 / 0.0420 binary, 0.0460 / 0.0435
   continuous; PS_SAM's least inflated 0.0705 / 0.0590 and 0.0775 / 0.0685). Both methods adjust for the measured covariates,
   PS_SAM with the residual imbalance of finding 3; the two histories are separate draws with their own anchors, so the
   contrast is not an isolated effect of the covariate shift.
5. **PSCL with A = 0 is not NO_BORROW:** binary 0.043-0.045, anti-conservative against the nominal one-sided 0.025
   (still below the 0.05 cap), against 0.030-0.033 for NO_BORROW. It is the stratified Wald analysis of the current trial
   alone, with about 10 controls per stratum (the same as in `examples/oc_demo_pscl`). A = 2 is lower (0.029-0.034);
   that a little borrowing stabilises the strata is a plausible reason, not shown here.
6. **Sensitivity, cap 10%** (`calibration_cap0.1.csv`, same replicates as the selection, not validated): both methods
   qualify. PSCL A = 10, worst case 0.0660-0.0775, gain +0.07 to +0.10; PS_SAM with wide trim (continuous also "_ui"),
   delta 0.25-0.35 SD, worst case 0.083-0.094, gain +0.18 to +0.21. With default trim and vague component only, PS_SAM
   qualifies on binary (delta 0.35 SD: 0.0995 and 0.0765) and not on continuous (0.216-0.278).
7. **The no-decision rule does not change any selection.** Selecting on the rates over decided replicates only gives
   the same settings and statuses (continuous A = 5: 0.046023 and 0.043522 instead of 0.0460 and 0.0435). The strict
   rule considered first (every replicate must decide) would have excluded every continuous PSCL setting.

## Design review record

Self-checks (Claude): (1) the criterion and its constants (cap, nine drifts, effect 0.4 SD, 2,000 replicates, threshold
0.975) equal the summary-level calibration's, and the selection is the same function (`calibrate_oc.calibrate`, with the
planned drifts passed explicitly); (2) the drift and effect algebra exact to 1e-9 on all four histories, and every ladder
setting valid against the register's parameter schema (tests); (3) the NO_BORROW anchor, run in both families of every
scenario, identical between them (checked by the collector), and the undecided PSCL replicate traced to its cause
(replicate 1835, a stratum with one treated patient) before choosing how to count it.

GPT-6 astra (Codex CLI, reasoning effort high):
- Round 1 (design and code, before results): no error in the drift / effect algebra, the history handling or the Wald
  conversion; the anchor preferred to the raw or PS-weighted history mean; the binary SD unit defensible if labelled.
  Asked for: no failed fit or undefined decision to slip through the selection (adopted as "every replicate counts, an
  undecided one is not rejected" after the PSCL case appeared; Codex had offered this as the alternative to requiring
  every decision); a validation of the chosen settings on fresh data with saved decisions, for an unbiased power and a
  paired PSCL - PS_SAM SE (done); labels for the "_ui" component and the binary scale (done); a bracketing check in the
  root finder, a guard against a zero Wald SE, provenance checks (results from one committed revision), and tests for
  eligibility, anchor agreement and the Wald equivalence (done). Not done: monotone coupling of binary outcomes across
  drifts (NumPy's binomial draws are not monotone in p; this does not bias any rate, only the common-random-number
  variance reduction across drifts) and more histories per setting (below).
- Round 2 (the results and this write-up): 130 numbers checked against the CSVs, all matching. Corrected: finding 2
  (1/2 is the weight's limit as delta -> 0, not a floor; the claim that meeting the cap needs an unexposed parameter was
  removed), finding 3 (the two mechanisms are not separable additively; "_ui" changes location and scale; the default
  trim also leaves bias and imbalance), finding 4 ("adjust for", not "remove"), finding 1 (validation slightly above 0.05,
  within one MC SE), finding 5 (anti-conservative against 0.025). The gain over no borrowing now uses the every-replicate
  rule too (the R summariser had paired only decided replicates; continuous imbalanced A = 5: 0.0265 instead of 0.0270);
  in the validation the gains and their paired SEs are computed from the saved decisions. The validation collector now
  checks that every replicate is present once and that the saved decisions reproduce the summary; "unknown" provenance
  is rejected; validation.csv records the revisions of both runs. Type I errors in the main table have 4 decimals.
- Round 3 (the round-2 fixes and the records written from this file): the round-2 fixes confirmed, all 1,360 gains and
  the three calibration tables reproduced. Fixed: the validation collector now also checks the number of decided
  replicates and the all-replicate rate against the summary (it had compared rates over the decided ones only, so an
  all-missing file would have passed), with tests; a leftover "1/2 floor" here; the records' wording, which had dropped
  qualifiers kept here: "no tested setting" (not "however tuned"), the continuous 0.216-0.278 is the best tested delta
  with default trim and vague component, and PSCL's choice met the cap in calibration while its binary validation
  estimates sit just above 0.05; four decimals for PSCL A = 10 (0.0660-0.0775); the register's older "continuous OC not
  yet simulated" line for PSCL dated; the `updated` dates. No new substantive issue in the design.

### Review of the prior-odds rerun (2026-10-29)

Self-checks (Claude): (1) the engine change mirrors SAM's (75f397c) and SAMprior's own `SAM_weight.betaMix` /
`.normMix`, which divide R by the odds; odds 1 gives identical weights, estimates and decision probabilities (tests);
(2) the rerun reproduces all 1,360 rows of the first run exactly, among them those of the 64 dirty-provenance tasks in
the first run's families;
(3) the claim that only the unit-information component lets continuous PS_SAM qualify: all 18 qualifying continuous
settings per history are "_ui"; with the plan's vague component the lowest is 0.0755-0.0835 (wide trim) and
0.0685-0.0785 (default trim).

GPT-6 astra (Codex CLI, high):
- Round 1 (engine, register, ladder, before results): the engine change correct on both endpoints. Asked for: odds below
  0.01 if the default-component ladder fails (not run; finding 4 says so); a note that PS_SAM now searches far more
  settings than PSCL, and finer PSCL steps between 5 and 10 (added: A = 3, 4, 6-9); the 2026-10-28 choice rerun in the
  validation (added, `calibration_without_odds.csv`); more tests (odds above 1, NA / NaN / Inf / logical, the continuous
  schema, decision identity at odds 1, a selector test without simulation: added); register wording (R divided by the
  odds; the binary limit holds for an informative mean inside [0.01, 0.99]: added).
- Round 2 (results and this write-up): all calibration files reproduced from the summary, tables and ranges checked.
  Corrected: finding 1 now compares the calibration-selected settings, not powers at a confirmed 5%; finding 2 had the
  wrong methods above 0.05 on fresh data (PS_SAM in all four histories, PSCL in the two binary ones) and attributed the
  gap to selection bias, now stated as a possibility, with the crossing type I curves; "within the tested ladder"
  (finding 4); "in three histories" (finding 5); the undecided-fit count (340 of 680,000); a stale limit; the dirty-task
  regression covers 64 of the 129 tasks (those in the first run's families). The same corrections in the register, the
  checklist rows and EVALUATION.
- Round 3 (the round-2 fixes): no substantive issue; all calibration files, the 1,360 earlier rows and the 31 checklist
  rows reproduced. Fixed: "four MC SEs apart" removed (an independent-binomial approximation gives about 2.6, and these
  are maxima at different drifts); "in calibration" added to the short summaries; the PS_SAM design note's parameter list.
  Not changed: the agent's planning prompt lists PS_SAM's parameters without `prior_odds` (as for SAM's prior odds on
  2026-10-28); the prompt refers the agent to the register schema, and changing it would need a new prompt version and a
  benchmark rerun.

## Limits

- On fresh data PS_SAM's chosen settings exceed 0.05 in all four histories and PSCL's in the two binary ones (finding 2);
  the criterion selects on the same replicates it reports, and its cap is checked at nine drift points.

- Conditional on four realised histories (one per endpoint and covariate setting) and one current-trial size (100 + 50).
  Another draw of the history could change the chosen PSCL A by a step; the two histories of an endpoint also differ in
  sampling noise, not only in covariate shift.
- The cap is checked at nine drift points; the chosen settings sit at it in calibration (finding 2 for fresh data).
- PS_SAM's ladders are finite. Without prior odds no tested setting qualified (the weight tends to 1/2 as delta -> 0);
  with the plan's flat vague component on continuous data no tested odds (down to 0.01) qualified, and smaller odds were
  not tried.
- Binary outcomes with a drift of +-0.5 SD move the control rate from 0.37 to 0.13 or 0.62, a wide range; the worst cases
  sit at -0.125 to -0.5 SD.
- Continuous poor overlap is not in this grid (two fixed histories per endpoint: balanced and a 0.5 SD shift). It is run
  for PSCL in the redrawn-history design of examples/oc_demo_pscl (codebase/methods/B2_pscl/runs/7, 2026-11-27):
  external covariates shifted 1.5 SD with SDs × 0.6, 54–55 % of the external controls trimmed, 83 of 100 borrowed at
  A = 100; type I error 0.023–0.036 at A ∈ {0, 25, 50, 100}, coverage 0.94–0.95; under the effect a control-mean bias of
  +0.09 (0.013 outcome SD) at A = 100 and a power gain of 0.68 → 0.71 only. 2–3 of 1,000 PSCL fits fail there (psrwe's
  overlap integration).
