# Parameter sensitivity of the borrowing methods: design

Steve (2026-11-29), following the professor's points of 2026-11-23: for every method and every tuning parameter, show
(1) what the parameter does (which direction borrows more), (2) how sensitive the type I error is to it, and (3) how
much power each extra point of type I error buys. The platform methods come first, as the worked example for the
teammates (Jiayue, Sijia, Zhenyu), who then test the methods they reproduced with the same metrics and data.

Why a trade-off and not a claim of type I control: in these simulations, every setting that gains power at drift 0
also raises the type I error at some simulated drift (the tables below show by how much). Kopp-Schneider, Calderazzo
and Wiesenfarth (2020, Biometrical Journal) prove a version of this under their conditions: conditional on the external
data, and when a uniformly most powerful test exists, borrowing cannot raise power while keeping the type I error at the
nominal level for every true control value. Their result does not cover every method or reference here (the covariate
analyses, for example); the measured trade-off is what this package delivers.

## Metrics (summarize.py)

For one history and one current-control size, each setting of a method (one parameter moved along a ladder, the others
held) gets:

| quantity | definition |
|---|---|
| type I, drift 0 | rejection rate with no treatment effect when the current control's true value equals the historical anchor |
| worst type I | the largest of the rejection rates with no treatment effect at the simulated drifts inside the window (+-0.5 SD, the window of Steve's 2026-10-27 criterion; nine points), and the drift where it occurs; not a supremum over a continuous window |
| power, drift 0 | rejection rate with the effect (0.4 SD) at drift 0 |
| largest type I increase | max over the simulated drifts of (rate of this setting - rate of the ladder's reference) at the same drift |
| power gain | power of this setting - power of the reference, at drift 0 |
| step from previous | against the previous ladder value: the largest type I change at any one drift (and where) and the power change; not normalised per unit of the parameter (ladder spacing is uneven) |
| budget read-off | per ladder, the largest power gain among the settings whose largest type I increase is at most +1, +2.5 or +5 percentage points, with the cost actually spent and its drift |

Drift sign (all three grids): drift = the historical controls' advantage over the current controls' true value, in SD
units, signed in the outcome's good direction. Negative drift = the history did worse, so borrowing makes the treatment
look better (the type I error rises); positive = the history did better, so borrowing can hide a real effect. Checked on the rows: continuous single1 (higher is better) drift -0.375 has the
current control at 53.75 against a history of 50; Crohn (lower is better) at -77.8 against -44.8; binary at 0.465
against 0.293.

Reference: no borrowing (Beta(1, 1) or flat priors, same threshold), with the paired difference and its SE from the
simulator (same replicates, same random numbers). A row's paired difference counts only if the file says its reference
is no_borrow or, for files without that column (covariate_calib_v1), if it equals this rate minus the no-borrowing rate of
the same cell. When a method's own zero-borrowing end is a different analysis and the grid has it (test-then-pool
alpha = 1: a Wald/chi-square procedure on the current trial; PSCL A = 0: a covariate-adjusted frequentist estimate;
commensurate prior without the external controls: its own Bayesian model), the ladder is measured from that end instead,
because the question is what the parameter buys; the absolute rates of that end are printed with the table. Those
differences are not paired in the summary files; their SE is the independent-settings approximation
sqrt(se1^2 + se2^2), which can be too large or too small (common random numbers do not guarantee a positive
covariance); a setting compared with itself gets 0 with SE 0. Where the zero end gives the no-borrowing decisions exactly
(fixed power prior a0 = 0, discount prior alpha_max = 0) or by design (robust MAP w = 1), no borrowing is the reference.

The SE printed with a maximum is the pointwise SE at the drift where it occurs; the budget read-off chooses and reports on
the same replicates, so the chosen gain is slightly optimistic. Read-offs are empirical and restricted to the simulated
settings and drifts.

Ordering: ladders run from less to more borrowing where the parameter is monotone. SAM's and PS_SAM's delta is not a
monotone borrowing knob (on continuous single1, n_c = 20, the mean weight falls from 0.46 to 0.42 as delta goes from 0.05
to 0.2 SD at drift 0, and from 0.40 to 0.26 at drift -0.375): those ladders are ordered by delta and labelled so.

Completeness: a setting with any rate or paired difference of the window missing, or without its drift-0 power cell, is
kept as an incomplete row and never chosen by a budget; `--drifts` declares the grid so that a drift missing everywhere
is caught.

## Cases and why

All three grids are already simulated; this package only re-summarises them.

| grid | endpoint | histories | n_c (n_t = 2 n_c) | drifts | effect | replicates | why |
|---|---|---|---|---|---|---|---|
| examples/oc_full/continuous_calib_v1 (2026-10-27/28) | continuous | homog3, hetero3 (3 studies, same pooled mean, Q = 2 vs 18), single1 (1 study, n = 300), crohn (RBesT, 6 studies) | 20, 50 | 9, -0.5..+0.5 SD | 0.4 SD | 2,000 | the fixed-history comparison Steve chose; heterogeneity contrast; one real case |
| examples/oc_full/track_s_binary_pilot (2026-11-01) | binary | homog3, hetero3, single1, 3 realised histories each from the history bank | 20, 50 | 9, -0.5..+0.5 SD, the SD fixed at sqrt(0.30 x 0.70) = 0.458 for every history (+-0.23 on the rate scale) | 0.4 SD (+0.18) | 500 | the same ladders on binary data |
| examples/oc_full/covariate_calib_v1 (2026-10-28/29) | binary and continuous, participant level | balanced / imbalanced covariates | 50 | 9, -0.5..+0.5 SD from an oracle-standardised anchor of the realised history; SD unit 7.11 (continuous marginal) or sqrt(p (1 - p)) at the anchor, 0.48 (binary) | 0.4 SD | 2,000 | PSCL and PS_SAM, compared only with each other (Steve, 2026-10-27) |

Ladders (docs/design/OC_CONTINUOUS.md section 9 and src/dynborrow/sim/track_s_binary.py): fixed power prior a0;
NPP a0 ~ Beta(1, b); robust MAP robust weight; SAM delta (likelihood-ratio weight) and the prior odds at four deltas;
test-then-pool alpha; discount prior Weibull scale; commensurate prior T; PSCL A; PS_SAM delta and prior odds for each
trim ([0.1, 0.9] default, [0.01, 0.99]) and vague part (plan default, unit information; continuous only). The priors
differ by endpoint: continuous robust MAP tau ~ HalfNormal(sigma / 2) and commensurate tau ~ Gamma(1, rate sigma^2 / T);
binary robust MAP tau ~ HalfNormal(0.5) on the logit scale and commensurate tau ~ Gamma(1, rate 1 / (0.21 T)). A test
checks that every configuration of the three grids is on a ladder or is a known non-ladder setting.

## Known limits and what is not covered yet

- Binary at 500 replicates: worst type I SE about 1.3 points near 10%.
- No rare-event binary example, no survival example (the simulator does not do survival), no heterogeneous five-study
  binary history: these need new runs.
- The own-end differences are unpaired; a rerun with the simulator's `paired_references` set to the zero ends would pair
  them.
- One parameter at a time, except SAM and PS_SAM (delta x prior odds).

## Review record

**Round 1 (Codex, 2026-11-29 17:51).** Purpose, metrics, cases and code as above. Codex reproduced all six output CSVs
from the 32,032 input rows and spot-checked five numbers (all matched). Findings and what changed:
- P1 a setting compared with itself got an SE of sqrt(2) x its own: now 0 with SE 0.
- P1 SAM / PS_SAM delta was labelled "larger borrows more"; the mean weight falls with delta: now "not monotone".
- P1 the binary report quoted the continuous priors: priors are now per grid (notes in the report header).
- P1 a missing paired difference shrank the maximum and could make an over-budget setting look within budget, and a
  missing cell dropped the setting silently: incomplete settings are now kept, flagged and never chosen; `--drifts`.
- P2 the budget table and the detailed tables used different references without saying so: both now use the ladder's
  reference, named in each table with its absolute rates.
- P2 the change in the worst type I error can hide a large rise at another drift (test-then-pool 1 -> 0.9: worst
  unchanged at 6.4%, +3.2 at -0.25): now the step reports the largest same-drift change and the power change.
- P2 SEs and read-offs looked more definitive than they are: wording above; the budget cell shows the cost and its drift.
- P2 PS_SAM trim and vague-part settings were simulated but not summarised: now ladders.
- P2 the plot filter dropped SAM and PS_SAM: the plot now uses explicit primary ladders.
- P3 the reports lacked the drift set, sign, SD, effect and threshold; binary titles now say which bank history.

**Round 2 (Codex, 18:05).** All six CSVs and all 1,050 budget selections reproduced; five new spot-checks matched; no P1.
Round-1 items fixed except the incomplete-data paths and part of the context. Changes:
- P2 an incomplete own zero end made the ladder fall back to no borrowing (a different estimand): the intended reference
  is kept and the comparisons are marked unavailable ("reference incomplete").
- P2 the step skipped incomplete values (a0 = 0.5 was compared with 0 when 0.1 was incomplete): the step is now only
  against the immediately previous value, and absent when that one is incomplete.
- P2 two crash paths (a blank no-borrowing rate in a file without reference_config; a group with no complete setting):
  guarded, with tests.
- P2 the drift was described as "how much worse the history did": it is the history's advantage (the examples were right).
- P2 the binary SD unit is fixed at sqrt(0.30 x 0.70) for every history, not taken at each anchor; the covariate units
  are stated.
- P3 the report now says that costs are estimates, maxima SEs pointwise, selection uncertainty not included, and that
  gains against different references are not a common budget; each budget cell shows the absolute worst type I error.

**Round 3 (Codex, 18:12).** Every round-2 fix confirmed with its reproduction; all 2,422 ladder rows and 1,050 budget
selections recomputed independently from the 32,032 input rows; three fresh spot-checks matched; no numerical change.
One P2: the opening stated the Kopp-Schneider et al. result too broadly (it assumes a uniformly most powerful test,
conditional on the external data); now stated with its conditions, and the trade-off motivated by what the simulations
show.
