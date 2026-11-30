# Fair-start benchmark, Track S, binary endpoint: infrastructure and pilot (2026-10-31)

Track S compares the summary-level borrowing methods (power prior, normalized power prior, robust MAP, SAM,
test-then-pool, discount prior, commensurate prior) on a binary endpoint under the fair-start protocol of
`docs/design/BENCHMARK_PROTOCOL.md`: every method's borrowing hyperparameter is chosen by the same declared rule, the
choice is frozen, certified on independent replicates, and evaluated on a third set of replicates. This note covers what
was built for the binary endpoint, the decisions taken on the way, the pilot run, the reviews, and how to run it. The
continuous endpoint's earlier calibration is `docs/design/OC_CONTINUOUS.md` section 9.

## 1. The pipeline

| Step | Script | Output |
|---|---|---|
| History bank | `scripts/make_history_bank.py` | `examples/oc_full/history_bank/<design>/manifest.json` |
| Screening grid | `scripts/make_oc_grid.py --calibration` | a spec bundle (`specs.jsonl`), `refused.csv`, `prefit_specs.jsonl` |
| Joint screening grid (every method's parameters jointly; `benchmark/param_sensitivity/JOINT_DESIGN.md`) | `scripts/make_oc_grid.py --joint` | the same files plus `cost_estimate.csv` |
| Run | `engines/exec/prefit_map.R`, `rockfish/oc_bundle.slurm` | one tarball per array task |
| Collect | `scripts/collect_oc.py` | `oc_summary.csv`, `oc_results.tar.gz`, `cost_ledger.csv`, and `reps_scores.csv.gz` when the run kept per-replicate files |
| Select at a budget | `scripts/calibrate_oc.py --cap c --slack s` | `calibration_cap<c>_drift0.5_slack<s>.csv` |
| Freeze, write the certification grid | `scripts/certify_calibration.py specs` | `frozen.csv`, `freeze.json`, a spec bundle |
| Certify and evaluate | `scripts/certify_calibration.py report` | `certification.csv`, `certification_points.csv`, `evaluation.csv`, `reps_needed.csv` |

Everything the three generating scripts share (designs, drift unit, domain, seeds, ladders, scenario builder) lives in
one module, `src/dynborrow/sim/track_s_binary.py`, so the bank, the screening grid and the certification grid cannot
drift apart.

## 2. History bank

Three designs, with the generating parameters of the old binary grid (`scripts/make_oc_grid.py`) and the history shapes
of the continuous grid:

| Design | Studies | Population model |
|---|---|---|
| homog3 | 3 x 100 | every study's count is Binomial(100, 0.30) |
| hetero3 | 3 x 100 | Binomial(100, p_j) with fixed study rates 0.25 / 0.30 / 0.35 (the old grid's spread of 0.05) |
| single1 | 1 x 300 | Binomial(300, 0.30), the pooled information of homog3 in one study |
| homog5 | 5 x 60 | Binomial(60, 0.30): homog3's 300 patients in five studies |
| hetero5 | 5 x 60 | Binomial(60, p_j) with fixed study rates 0.25 / 0.275 / 0.30 / 0.325 / 0.35: hetero3's range of rates in five studies |

homog5 and hetero5 differ from homog3 and hetero3 only in the number of studies (same total and the same range of study
rates); they enter the joint tuning grids (`benchmark/param_sensitivity/JOINT_DESIGN.md`), while `--calibration` keeps
the first three designs as its default. Six rare-event designs (single1r 1 x 600, homog3r 3 x 200, hetero3r 3 x 200 at
p0 x 0.75 / 1 / 1.25, each at p0 = 0.05 and 0.10) form a second family with drift on the log-odds scale and their own
domain and units; they are for the joint grids only and are described in `JOINT_DESIGN.md`.

The population pooled control rate is 0.30 in every common-rate design. K = 30 histories per design are drawn and committed; history
k of design d (its position in `DESIGNS`) uses numpy's legacy `RandomState(31,000,000 + 1000 d + k)`, whose stream numpy keeps frozen, and
`make_history_bank.py --check` regenerates the bank and compares it with the committed files. The counts in the manifest
are what the specs use (`historical` entries with `n` and `x`, `history_mode: fixed`).

Each history records, for both experiments, whether the protocol's whole window lies inside the declared domain. Four of
the 150 common-rate histories do not: hetero3 history 20 has a pooled rate of 0.247, so the +0.5 SD end of its conditional
window puts the current control rate at 0.018; homog5 history 29 and hetero5 histories 15 and 26 likewise. Every
rare-event history has its window. It is counted (`summary.conditional_window_unavailable`), skipped by the screening
grid and listed in the calibration output; it is not redrawn, because redrawing would change the history distribution.

## 3. Two experiments on one bank

A realized history can enter two different experiments (Codex design review, round 1, finding 5). Every spec records which
one in its design block (`experiment`, `anchor`, `anchor_rate`).

- **Conditional stress test** (`conditional`): drift is measured from the realized pooled rate of that history (sum of
  counts over sum of sizes). Only the current trial is simulated; the numbers are conditional on that history. This is
  what the continuous calibration did.
- **Repeated-history experiment** (`repeated`): the population parameters are fixed and drift is measured from the
  population rate 0.30. The realized history is one draw of many. Its results are meant to be summarised across
  histories (not built here: K = 3 is too few), never averaged with the conditional ones.

Tuning information (Codex round 2, finding 4): a deployable tuning procedure sees only the realized history and the
declared design. So the deployable path is: screen on the conditional grid, freeze, then certify and evaluate the frozen
setting in either experiment (`certify_calibration.py specs --experiment repeated` evaluates conditionally tuned settings
at population drifts). Screening directly on the repeated grid tunes with the population rate known; `frozen.csv` labels
such a freeze "oracle-assisted tuning".

## 4. Drift, effect and the declared domain

- Drift is on the risk scale, in units of a fixed agreement-reference SD: sqrt(p (1 - p)) at the population control rate
  0.30, which is 0.458. The SD is the same in both experiments and at every drift, so a window has the same width in risk
  for every history (round 2, finding 7 asked for a fixed reference SD).
- Positive drift means the history's rate is higher than the current control's ("history better", since a higher rate is
  the benefit). Negative drift makes borrowing favour the treatment, so type I error inflation sits on the negative side.
  The current control rate is the anchor minus drift times 0.458.
- The power scenarios use a risk difference of 0.4 SD (0.183), the binary analogue of the continuous grid's 0.4 SD.
- Current trial: n_c = 20 or 50 controls, twice as many treated.
- **Declared domain**: every true rate of a scenario (current control, current treatment, each historical study's
  population rate) must lie strictly inside (0.02, 0.98). This is a design restriction, stated as such. A scenario outside
  it is refused and recorded; probabilities are never clipped. A refusal says whether the rate was not a probability at
  all or a valid probability outside the declared domain.
- The window is all-or-nothing per history: if any scenario the protocol needs for a history (the window drifts and
  midpoints under the null, the window drifts with the effect) is refused, the whole history is "window unavailable".

Drift points:

| Set | Drifts (SD) | Used for |
|---|---|---|
| window | -0.5 .. +0.5 in steps of 1/8 (9 points) | screening (null), evaluation (effect) |
| G | -0.5 .. +0.5 in steps of 1/16 (17 points) | certification (null): pass / fail |
| stress | -0.75 and +0.75, where the domain allows | certification (null): reported, not pass / fail |

At a control rate of 0.30 the +0.75 SD stress point is never a probability (the current control rate would be about
-0.04), so only -0.75 SD is run. The +0.5 SD end of the window puts the control rate at 0.07 at the population rate, and
at 0.03 for the lowest realized history of the pilot.

## 5. Ladders, zero-borrowing limits and the trial-only reference

`calibration_configurations()` holds 100 settings. Every ladder runs from more to less borrowing and ends in a setting
that borrows nothing under the method's own analysis (Codex round 1, Q8):

| Method | Ladder | Zero-borrowing limit |
|---|---|---|
| power prior | a0 0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002 | a0 = 0 |
| robust MAP (tau HalfNormal(0.5), MAP fitted once per history) | robust weight 0.05 .. 0.9 | robust weight 1 (the Beta(1, 1) component alone) |
| SAM (pooled Beta informative prior) | delta 0.5 .. 0.05 SD (7), and delta 0.5 / 0.35 / 0.2 / 0.1 SD x prior odds 0.3 / 0.1 / 0.03 / 0.01 (16) | the no-borrowing analysis (weight 0) |
| test-then-pool (chi-square) | alpha 0.05 .. 0.95 | alpha 1 (never pools: the current-only Wald test, its own analysis) |
| discount prior (Weibull, shape 3) | Weibull scale 0.135 .. 5 | alpha_max 0 |
| NPP | a0 ~ Beta(1, b), b = 1 .. 1000 | the no-borrowing analysis (a0 = 0) |
| commensurate | tau ~ Gamma(1, 1 / (T v)), T = 100 .. 0.3 current-control patients' worth of logit-scale precision, v = 0.21 | the same model without the external data (drop_external, tau fixed at 1) |
| trial-only reference R2 | no borrowing, posterior-probability threshold 0.99 .. 0.88 in steps of 0.005 | (0.975 is the rule R1) |

- SAM and NPP can approach the no-borrowing analysis but not reach it with their parameters (prior odds must be positive;
  b must be finite). At the limit both reduce exactly to the Beta(1, 1) analysis, so `calibrate_oc.py` adds the
  no_borrow results to their ladders as `sam_zero_limit` and `npp_zero_limit` (column `config_run` names what was run).
- The commensurate end is the model's own analysis with the external likelihood removed (new engine parameter
  `drop_external`, register COMMENSURATE 1.1 to 1.2), with tau fixed at 1 so the current control log-odds keeps the proper
  prior N(0, 10^2 + 1). It is not the Beta(1, 1) analysis, and it is not the literal limit tau -> 0 either: that limit's
  flat logit prior can leave the posterior improper when a trial has no control events, and a small fixed tau (the first
  draft used 0.01) still centres the current control on the history-informed external log-odds (Codex design review).
- **Test-then-pool at alpha 1** is the current-only Wald test. The design review found that its one-sided Wald
  statistic was undefined (NaN) when both arms sit at the same boundary rate (for example no events in either arm, which
  happens with probability 0.15 in one pilot cell): the zero SE times sign(0) gave no decision. It now gives z = 0 and
  p = 1/2, no rejection (register TEST_THEN_POOL 1.1 to 1.2); every other case is unchanged.
- **Binary SAM prior odds** (register SAM 1.2 to 1.3): the binary engine now reads `prior_odds` exactly as the
  continuous SAM 1.2 does, SAMprior's posterior-probability-ratio weight w = 1 / (1 + R / prior_odds). Odds 1, or no
  odds, is the likelihood-ratio weight bit for bit, so earlier results are unchanged. Reason: the likelihood-ratio weight
  tends to 1/2 as delta goes to 0, so without odds SAM cannot reach small borrowing (the continuous calibration showed
  the same).
- **Trial-only reference R2** (round 1, finding 2; Steve's decision of 2026-10-31): the no-borrowing analysis with its
  own posterior-probability threshold on a ladder. Its most powerful member that qualifies at the same budget is chosen,
  frozen once and certified like any method; a failure is reported as uncertified, never replaced. The 0.975 rule (R1) is
  one candidate of that ladder, not automatically R2 at any budget: R2 at each budget is whatever the selection returns.
  R1 stays in the tables as a labelled, uncalibrated orientation point; gains are claimed only over the same-budget R2.
  The simulator gained a per-configuration threshold for this (`rule: {probability}` on a configuration;
  `engines/R/80_simulate.R`). Every R2 member shares the trial-only analysis's posterior probability, so with the
  replicate-level scores stored (`reps_scores.csv.gz`, below) R2 can be retuned at any threshold without refitting
  (`calibrate_oc.py --r2-step`, a grid between the ladder's ends, never outside them). The freeze must use the same
  grid (`certify_calibration.py specs --r2-step`): it reselects R2 from the scores, and the retuned member nb_s<t> is
  rebuilt for certification from its threshold. Gains are reported as "gain over the calibrated trial-only reference", not as gains
  attributable to borrowing: beating one trial-only family does not identify a borrowing effect (round 2, finding 3).
- **Ladders and their outcomes**: each ladder covers the method's declared parameter domain and was fixed in the code
  before screening; any later thinning has to be judged against all three budgets. At each budget the selection reports
  `ladder_outcome`: no qualifying setting, every setting qualifies (the domain boundary is reached), the choice at the
  declared most-borrowing setting or at the declared zero-borrowing limit, at the most- or least-borrowing setting of a
  truncated ladder (a screening run on a subset, `--configs`), or inside. These are outcomes; they are never repaired by
  adding points to a ladder or by moving the 0.975 decision threshold. Retuning R2 from stored scores first checks that
  the scores reproduce the screening summary (the replicate count, and every stored member's rate exactly), and the
  collector merges scores on `--add` only if a replicate present in both runs agrees, before anything is replaced.

## 6. Seeds

simulate.R draws replicate i of a spec with seed s from data seed 1000 s + i and runs the engines with that plus an
offset. Track S uses three streams, spec seed = stream base + 1000 x slot, slot = 50 x design index + (k - 1):

| Stream | Data seeds | Engine seeds (+1e9) |
|---|---|---|
| screening | 100,000,001 .. 300,000,000 | 1.1e9 .. 1.3e9 |
| certification | 300,000,001 .. 500,000,000 | 1.3e9 .. 1.5e9 |
| evaluation | 500,000,001 .. 700,000,000 | 1.5e9 .. 1.7e9 |

The six ranges are disjoint for up to 4 designs x 50 histories and 1,000,000 replicates, and below R's integer limit.
Designs from the fifth on (hetero5 and later) use an extended layout in the free range: spec seed = stream base + 100 x
slot, slot = 50 x (design index - 4) + (k - 1), bases 700,000 / 800,000 / 900,000, so each history holds 100,000
replicate seeds:

| Stream (extended layout) | Data seeds | Engine seeds (+1e9) |
|---|---|---|
| screening | 700,000,001 .. 800,000,000 | 1.7e9 .. 1.8e9 |
| certification | 800,000,001 .. 900,000,000 | 1.8e9 .. 1.9e9 |
| evaluation | 900,000,001 .. 1,000,000,000 | 1.9e9 .. 2.0e9 |

for up to 20 more designs; a spec of such a design holds at most 100,000 replicates. Every block of every design and
stage is checked disjoint from every other, engine seeds included, in `tests/test_track_s_binary.py`. Within one history and stage every scenario shares its
seed, so drifts, effects, sample sizes and configurations see common random numbers; different histories get
independent current trials. The robust MAP prior of a history is fitted once with its own seed
(`engines/exec/prefit_map.R`) and is part of the frozen procedure, so all three stages use the same MAP prior.

## 7. Selection, freeze, certification, evaluation

- **Selection** (`scripts/calibrate_oc.py`): Steve's criterion with the budget as an argument (`--cap`, with `--slack` or
  `--slack-fraction`). A setting qualifies if its null results are complete at every planned window drift, its largest
  observed type I error over the window is at most cap - slack, and it has a power at drift 0; the qualifying setting with the highest power at drift 0 is chosen. The
  screening results are stored once, so the selection reruns at 0.025, 0.05 and 0.08 without new fits. Every row carries
  R1 and R2 (their largest type I error and power) and the gains over them.
- **Freeze** (`certify_calibration.py specs`): per budget, history, n_c and method, the choice is written to `frozen.csv`
  before any certification replicate is drawn, with R1 always frozen. A method with no qualifying setting is "not
  frozen" and nothing is certified for it.
- **Certification contract** (round 2, findings 1 and 2): the frozen settings run on the certification stream under
  the null at the 17 points of G, with the fixed history and the declared nuisance values. At each point, the one-sided
  Clopper-Pearson upper bound for the type I error at level 1 - 0.05 / 17 (Bonferroni over G: simultaneous 95%
  confidence per frozen procedure). A failed fit or a replicate without a decision counts as a rejection, so the bound
  holds whatever it would have decided. "Certified at cap c on G" means every bound is at most c. This is gridwise Monte
  Carlo certification: nothing is claimed between grid points, for other nuisance values, or for the composite null.
  Stress points get the same bounds but are outside pass / fail. A procedure that fails is reported "uncertified" with
  its bounds and is never replaced by another candidate. A second column states the same jointly, Bonferroni over every
  frozen procedure x point at that budget.
- **Per-cap slack and certification size**: the slack s(c) is an input (`--slack` or `--slack-fraction`) and so is the
  certification size N(c) (`--reps`); run one certification grid per budget, `--caps c --reps N(c)`, sized for
  whole-grid passage (reference with s = 0.2c: 24,600 / 12,100 / 7,400 replicates per point at 0.025 / 0.05 / 0.08).
- **Evaluation**: the frozen settings on the evaluation stream with the effect at the 9 window drifts: power at drift 0
  with its Monte Carlo SE, the paired gain over that budget's R2 (and over R1, for orientation; the simulator's
  `paired_references`), and the mean power over the window. One-sided 95% lower bounds for the gains over R2 are
  simultaneous over the whole evaluated family of the report, every budget at once (the confirmatory family is budgets x
  methods; here also x history x n_c; Bonferroni, normal approximation). A report covers only its own grid, so when the
  budgets are certified in separate grids, `certify_calibration.py claims <grid> <grid> ... --out <grid>` pools their
  evaluations into one family and writes `claims.csv`; the per-grid bounds are then not the confirmatory ones. `claim` follows the bound: "positive gain" only
  where it is above 0, "gain of at least 0.05" only where it is above 0.05, otherwise "no claim".
- **Replicate-level scores** (`reps_scores.csv.gz`, written by `collect_oc.py` when the array ran with `REPS_OUT=1`): the
  trial-only posterior probability of every screening replicate (for R2 at any threshold) and every frozen setting's
  posterior probability in every evaluation replicate at drift 0 (paired outcomes, for other simultaneous procedures than
  Bonferroni). Certification needs only counts and keeps none. For a full K = 30 run this is about 3.6 million screening
  and 2.5 million evaluation rows.
- **Replicate plan** (`reps_needed.csv`): the certification replicates needed for a 90% chance to certify, for slack
  s = 0.1, 0.2 and 0.3 times the cap: with one worst point at cap - s, and with all 17 points at cap - s (the protocol's
  whole-grid sizing: the 17 per-point failure probabilities must sum to at most 0.10, a union bound that needs no
  independence between points); then at each frozen procedure's fresh worst-point estimate (a plug-in, itself noisy).

## 8. Pilot (2026-10-31)

R1 below is the 0.975 rule, an orientation point; the comparisons that count are with the same-budget R2.

Scope, as ordered: the conditional experiment, K = 3 histories per design (9 histories, all with their window
available), n_c = 20 and 50, 500 replicates, all 100 settings. Screening = 180 scenarios (the null at the 9 window drifts
and the power at drift 0, per history and n_c). Frozen at budget 0.05 with slack 0.01, then certified and evaluated
with 500 replicates per point, in both experiments. Results: `examples/oc_full/track_s_binary_pilot/` (screening,
`oc_summary.csv`, `oc_results.tar.gz`, `cost_ledger.csv`, `map_priors.json`, the four calibration files),
`track_s_binary_pilot_cert/` and `track_s_binary_pilot_cert_repeated/` (freeze record, certification, evaluation).
With 500 replicates the Monte Carlo SE of a rejection rate near 0.04 is 0.009, so every number below is a pilot number.

**Cost and timing** (screening: 9,000,000 fits, 0 failed; 99.6 engine-hours; 180 array tasks of 32-39 minutes each
on one core, about 70 minutes of wall time with 120 tasks at a time; the MAP prefit of the 9 histories took about a
minute). Engine seconds per 1,000 fits (one core; the same at n_c 20 and 50 except the commensurate prior, 161 vs 176):

| Method | Seconds per 1,000 fits | Settings in the ladder | Share of screening time |
|---|---|---|---|
| no borrowing (R1 and the R2 threshold family) | 15.5 | 23 | 9% |
| test-then-pool | 15.8 | 10 | 4% |
| power prior | 25.3 | 10 | 6% |
| discount prior | 30.4 | 11 | 8% |
| SAM | 39.8 | 23 | 23% |
| NPP | 49.1 | 8 | 10% |
| robust MAP (MAP prior fitted once per history) | 49.4 | 8 | 10% |
| commensurate (Stan, 2 chains x 1,500) | 168.4 | 7 | 30% |

One screening scenario with all 100 settings takes about 66 engine-minutes per 1,000 replicates (33 minutes at 500). A full screening with K = 30, two n_c and 2,000 replicates (89 available histories)
would be about 356 million fits, about 3,900 engine-hours; at 1,000 replicates about 2,000.

**Numerical quality.** No fit failed. The commensurate prior had at least one divergent transition in 47-79% of its
replicates (1-4 of 2,000 draws in most), more with more borrowing; its no-external-data end had none. The robust MAP
warnings are the "one historical study: tau rests on its prior" note for single1; the test-then-pool warnings are the
note that its decisions are Wald tests. The MAP mixture approximations had R-hat at most 1.001 and quantile gaps up to
0.34 SD between the fitted mixture and the MCMC sample (`map_priors.json`).

**Selection on the screening replicates** (optimistic: the power is measured on the replicates that chose the setting).
Borrowing choices per budget (7 methods x 9 histories x 2 n_c = 126), with slack 0.2 x cap:

| Budget | Borrowing choices that qualify | R2 frozen | Median gain over R1 | Median gain over R2 | Share with gain over R2 > 0 |
|---|---|---|---|---|---|
| 0.025 | 4 of 126 | 17 of 18 | 0.000 | 0.000 | 0 |
| 0.05 | 101 of 126 | 18 of 18 | 0.024 | -0.006 | 0.32 |
| 0.08 | 118 of 126 | 18 of 18 | 0.076 | -0.048 | 0.11 |
| 0.05 without slack (the original criterion) | 108 of 126 | 18 of 18 | 0.047 | -0.022 | 0.20 |

- At 0.025 almost nothing qualifies: the no-borrowing analysis at the 0.975 rule already reaches 0.02-0.05 at some
  window drift (binary discreteness at control rates between 0.03 and 0.56), above the screening limit of 0.02.
- At 0.05 the median borrowing method gains 0.024 in power over R1 but nothing over the same-budget trial-only
  reference R2 (R2 itself gains 0.031 over R1 by lowering its threshold, to 0.95-0.985). Only SAM (with prior odds) has
  a positive median gain over R2, +0.020 (17 qualifying choices); power prior and NPP -0.020, robust MAP -0.013,
  commensurate -0.002, discount 0.000.
- At 0.08 R2 is ahead of every method's median.
- Test-then-pool almost never qualifies: its own no-borrowing end (alpha 1, the current-only Wald test) has a largest
  type I error of 0.058-0.090 at n_c = 20 (0.038-0.090 at 50), an anti-conservative small-sample test, not a borrowing
  effect. The commensurate model's own no-borrowing end (no external data) is anti-conservative too, 0.070-0.100 at
  n_c = 20, against 0.020-0.040 for the Beta(1, 1) no-borrowing analysis; its qualifying settings (T = 1 or 3) are the ones
  whose borrowing pulls it back below the limit. Analysis-specific zero limits therefore differ in their own error
  rates, which is why they are reported against both R1 / R2 and their own limit (protocol section 7.4).
- These are screening numbers on 500 replicates; the evaluation run below gives the fresh-data gains.

**Freeze, certification and evaluation** (budget 0.05, slack 0.01; 137 frozen procedures per experiment: 101 borrowing
choices, 18 R2 and 18 R1; 25 borrowing choices not frozen because no setting qualified: 16 test-then-pool, 6 more in
single1 history 2 at n_c = 50, where the no-borrowing analysis itself reaches 0.052, and 3 at n_c = 20, commensurate
twice and robust MAP once). Each experiment: 486 scenarios (17 points of G and the
-0.75 SD stress point under the null, the 9 window drifts with the effect), 1,782,000 fits, 0 failed, 24.2 engine-hours,
243 array tasks of 2-10 minutes (about 25 minutes of wall time). The report's identity checks passed: every executed
setting, threshold and robust MAP cache is the frozen one.

| | Conditional (drift from the realized history) | Repeated-history (drift from the population rate) |
|---|---|---|
| certified at 0.05 on G | 2 of 137 (R1 in homog3 history 1, n_c 50, bound 0.0496; R2 = threshold 0.985 in single1 history 2, n_c 50, bound 0.041) | the same 2 (bounds 0.0496 and 0.047) |
| uncertified | 135 | 135 |
| certified jointly (Bonferroni over 137 x 17) | 0 | 0 |
| largest Clopper-Pearson bound, range | 0.041-0.105 | 0.047-0.105 |
| fresh largest type I error over G, range | 0.018-0.068 (9 above 0.05, 27 above 0.04) | 0.022-0.068 (7 above 0.05) |
| stress point -0.75 SD, type I error range | 0.012-0.068 | 0.012-0.062 |
| fresh power gain of the borrowing choices over R1, median | +0.026 | +0.024 |
| over R2 at the same budget, median (share above 0) | -0.008 (0.34) | -0.006 (0.34) |
| gains over R2 with a positive simultaneous 95% lower bound (Bonferroni over 101) | 14 (8 SAM, 2 commensurate, 2 discount, 1 robust MAP, 1 power prior) | 10 |
| R2's fresh gain over R1, median | +0.030 | +0.032 |

Fresh-data median gain over R2 by method (conditional): SAM +0.020, discount 0.000, robust MAP -0.010, commensurate
-0.012, NPP -0.020, power prior -0.022 (Monte Carlo SE of a paired gain about 0.008). Every gain is a comparison of
uncertified procedures, so it is exploratory; the screening limit of 0.04 against fresh largest errors up to 0.068
shows the selection optimism that certification is there to catch.

**Replicate-level scores in the pilot.** The pilot's arrays ran without `REPS_OUT`, so their per-replicate files were
not kept. The trial-only scores were regenerated afterwards: the 180 screening scenarios rerun with only no_borrow and
`REPS_OUT=1` (the same seeds; 90,000 fits). Every rejection rate, coverage, RMSE, interval width and paired difference
is identical to the committed pilot; a few bias and Monte Carlo SE values differ in the 13th to 15th significant digit
(largest relative difference 7e-13), floating-point noise that changes no decision. The scores are in
`track_s_binary_pilot/reps_scores.csv.gz`, and every one of the 23 stored R2 members, recomputed from them, equals its
simulated rejection rate exactly (4,140 rows). Retuning R2 on a 0.001 grid from the scores
(`calibration_cap0.05_drift0.5_slack0.01_r2step0.001.csv`, screening data) moves its threshold by at most 0.004 and lowers
the borrowing choices' median gain over R2 from -0.006 to -0.016. The evaluation-stage paired outcomes were not
regenerated (about 16 engine-hours for both experiments); the full run keeps them.

**Ladder outcomes** (selection on the screening replicates, slack 0.2 x cap; borrowing methods and R2, 144 rows per
budget): at 0.025, 123 no qualifying setting, 11 interior, 4 at the zero-borrowing end, and R2 at the top of its ladder
(threshold 0.99) in 6 of 18 history x n_c, so its ladder does not reach far enough there; at 0.05, 111 interior, 25 no
qualifying setting, 8 at the zero-borrowing end; at 0.08, 136 interior and 8 no qualifying setting. No ladder was
extended because of these outcomes. Claims on fresh data at 0.05 (simultaneous over 101 gains): "positive gain" for 14
in the conditional experiment and 10 in the repeated one, "gain of at least 0.05" for none.

**Slack and certification size, from the pilot.** 500 replicates per point cannot certify anything near the cap: at
cap 0.05 at most 12 rejections in 500 pass the Bonferroni bound. For slack 0.1 / 0.2 / 0.3 x cap at cap 0.05 the
replicates for a 90% chance to certify are 29,700 / 7,200 / 3,100 with one worst point at cap - s, and 50,600 / 12,100 /
5,100 with all 17 points at cap - s (the protocol's whole-grid sizing). Plugging in the fresh worst-point estimates of the
frozen procedures that lie below the cap gives a median of 2,700 replicates (quartiles 1,700 and 4,900), but those
estimates come from 500 replicates and are themselves noisy. With slack 0.2 x cap and 12,100 replicates per point, a
full K = 30 run (89 available histories, 2 n_c, about 7 distinct frozen settings per history and n_c) would need about
3,800 engine-hours of certification per budget level and about 320 more for evaluation at 2,000 replicates, on top of
about 3,900 for screening at 2,000 replicates: certification is as expensive as screening, and the commensurate prior is
the most expensive method in both (188 engine-seconds per 1,000 fits in certification).

**What the protocol should reconsider (found by the pilot).**
- The +0.75 SD stress point does not exist at a control rate of 0.30 (the control rate would be negative), and +0.5 SD
  already puts it at 0.03-0.07; the binary window in risk units at 0.30 is asymmetric in difficulty (Codex: defensible
  as a broad stress window, not one of equal difficulty). A logit window, or a second baseline risk nearer 0.5, would
  change this.
- At budget 0.025 the window is barely usable: the no-borrowing analysis at the 0.975 rule is already at 0.02-0.05
  somewhere in the window, so with slack 0.005 only 4 of 126 borrowing choices and 17 of 18 R2 choices qualify.
- Analysis-specific zero limits are not error-neutral: the current-only Wald test (test-then-pool) and the commensurate
  model without external data are anti-conservative at n_c = 20 (up to 0.09-0.10), so those methods can qualify only by
  borrowing.
- The commensurate prior's divergent transitions (in 47-79% of replicates with the pilot's 2 x 1,500 MCMC) need a
  numerical-quality rule, or more adaptation, before the full run.
- Certification at the protocol's size costs about as much as screening.

## 9. Decisions taken in this session (defaults chosen here, open to change)

- SD unit at the population rate 0.30, not at each history's realized rate, so the window has the same width in risk for
  every history and in both experiments (the brief said "at the anchor"; the protocol, after its second review, says a
  fixed reference SD at the population rate).
- Effect 0.4 SD (risk difference 0.183) for power; n_c = 20 and 50 with 2:1 randomization; control rate 0.30 as in the old
  grid; hetero3 with fixed study rates (no random study effect), as the old grid.
- Declared domain (0.02, 0.98), open, on every true rate; the window is all-or-nothing per history.
- Stress points: only -0.75 SD (the +0.75 SD point is never a probability at 0.30); no negative-effect stress point in the
  pilot.
- Seeds: three streams, data and engine seeds disjoint; common random numbers within a history, independent current
  trials across histories (simpler uncertainty across histories than sharing them).
- Ladders: the continuous ladders transposed (SAM deltas and the commensurate T in SD and patient units); robust MAP with
  tau HalfNormal(0.5) and the register's MCMC settings for the one MAP fit per history; commensurate with 2 chains x 1,500
  iterations (500 warm-up), as the old binary grid, for cost.
- R2 ladder 0.99 .. 0.88 in steps of 0.005; NO_BORROW decision probabilities by 4,000 Monte Carlo draws, as the platform
  computes them.
- Certification: failed fits and replicates without a decision count as rejections; 95% per frozen procedure with
  Bonferroni over the 17 points; a joint column over every procedure x point; the pilot uses 500 replicates per point,
  as ordered, which is enough to exercise the code but not to certify anything near the cap.
- Slack per cap, s = 0.2 x cap (the protocol's reference): 0.005 / 0.01 / 0.016 at 0.025 / 0.05 / 0.08.
- Binary SAM gets prior odds (SAM 1.3); without them no SAM setting reaches small borrowing.

Open items for the full run (not done here): inverse-CDF data generation for stronger common random numbers across
drifts and sample sizes (rbinom consumes a variable number of uniforms, so shared seeds do not couple the counts
monotonically; this affects variance, not validity); a numerical-quality contract for MCMC warnings (they do not
invalidate a decision now); exact Beta superiority probabilities instead of 4,000 draws, which would remove a Monte
Carlo error of about 0.0025 near 0.975 (half a threshold step); what the repeated-history algorithm does with a history
whose window is unavailable or where no setting qualifies; uncertainty across histories (K = 3 is plumbing only, and
certificates are conditional on each history); a freeze-loading path (the specs step reselects from the screening
summary and rebuilds the settings by id; the report checks the executed parameters, thresholds and MAP cache against
`frozen.csv` and `freeze.json`).

## 10. Reviews

**Three self-reviews of the design, before the pilot.**
1. Statistics: the drift algebra and its sign (inflation on the negative side); the +0.75 SD stress point is not a
   probability at 0.30, so only -0.75 SD is run; the realized anchor can leave the domain (hetero3 history 20), counted,
   not redrawn; selection on the screening replicates is optimistic, which is why certification and evaluation use their
   own streams; 500 replicates cannot certify a setting near the cap (Monte Carlo SE 0.0088 at 0.04).
2. Code paths: every new behaviour is opt-in (a configuration's own threshold, extra paired references, binary prior
   odds other than 1, drop_external), so old specs must give identical results. Checked by running old and new code:
   the old grid generator's specs (both history modes, and with limit / seed / reps) are byte-identical; the continuous
   calibration file and its cap-0.1 sensitivity file are byte-identical; recollecting grid_v1, continuous_v1 and
   continuous_calib_v1 gives byte-identical summaries; the simulator's JSON output is identical, run time aside, on an
   old binary spec (9 configurations), a continuous spec (14) and a continuous calibration spec (73). Found and fixed: the
   MAP prefit spec reused a screening scenario id.
3. Protocol: budget as an argument of the selection only; slack and certification size per cap (updated when the
   protocol changed the same evening: proportional slack and whole-grid sizing, reproduced in a test at 24,600 / 12,100 /
   7,400 replicates); G with 17 points and stress points outside pass / fail; a failed procedure never replaced; R2 as a
   declared family and "gain over the calibrated trial-only reference"; tuning for the repeated-history experiment sees
   only the realized history (the certification step therefore takes `--experiment`).

**Codex design discussion** (GPT-6 astra, high reasoning, read-only, two rounds).
- Round 1 (seven questions on the drift unit, the zero-borrowing limits, seeds, certification, R2, the repeated
  experiment and bugs). Blocking: the commensurate limit was not zero borrowing (fixed: `drop_external`); the one-sided
  Wald test was undefined at zero SE (fixed: TEST_THEN_POOL 1.2); the report crashed when every fit failed at a point or
  when a budget had no R2 member (fixed). Also fixed: `refused.csv` is carried by the collector; the freeze is recorded
  (`freeze.json`, never overwritten, settings written in full, a frozen robust MAP setting needs its cache); evaluation
  reports decision counts and both certification statuses next to every gain; window means need every drift; the
  ledger reports engine time, not CPU time; the replicate plan scans every multiple of 100. Accepted as stated: the risk
  window at 0.30 ("a deliberately broad stress window, not one of comparable difficulty at every drift"), the SAM and
  NPP limits, the seed layout, the Bonferroni bounds, the R2 ladder (budget-feasible thresholds lie between about 0.935
  and 0.985), conditional tuning then population-anchored evaluation for the repeated experiment.
- Round 2 (the fixes): all resolved except a window mean that still averaged over an all-failed drift (fixed: a finite
  rate is required at every drift) and identity checks that were only recorded (fixed: the specs step checks that the
  screening run used the given MAP cache and refuses a job folder that already holds specs; the report checks the
  executed parameters, thresholds and cache). The open items above are the ones it accepted as deferred.
- Found while running the pilot: the identity check compared parameters as JSON text, and R writes 2.0 as 2, so a
  frozen discount-prior setting with Weibull scale 1, 2, 3 or 5 would have been refused; it now compares values (test
  added). After the rebase onto the Track P commits (which add a method to the dispatcher), one screening scenario
  (10 settings) and one certification scenario were rerun with the pushed code: 10 of 10 and 8 of 8 settings identical
  to the committed results, field by field.

**Codex code review before the push** (`codex review --base main`, three rounds).
1. A run without the MAP cache, whose robust MAP results record no cache, passed the cache check (fixed: every robust
   MAP result must name the frozen cache); certifying in the other experiment aborted the whole bundle on a history
   whose window is unavailable there (fixed: skipped and recorded, as in screening).
2. The cache was checked by path only, so a cache regenerated at the same path would pass (fixed: the collector stores
   a digest of the MAP priors each fixed-history result held, the freeze records the screening run's digest, the report
   requires it of every robust MAP result; for the pilot's freeze, written before the digest existed, the report takes it
   from the screening grid: one digest throughout screening and both certification runs). Recollecting the pilot added
   only that column; every other column, the cost ledgers and the four report files are byte-identical.

## 11. How to run

```
# once: the bank (committed; --check verifies it)
python scripts/make_history_bank.py
# screening grid, prefit, array (Rockfish, from the clone root; J = a job folder)
python scripts/make_oc_grid.py --calibration --k 3 --n-control 20,50 --reps 500 --out $J/specs
sbatch --wrap "source rockfish/env.sh; cd engines; Rscript exec/prefit_map.R --specs $J/specs/prefit_specs.jsonl --out $J/map_cache.rds --report $J/map_priors.json"
sbatch --dependency=afterok:<prefit> --array=1-180%120 --export=ALL,SPECS=$J/specs/specs.jsonl,OUT_DIR=$J,PER_TASK=1,MAP_CACHE=$J/map_cache.rds,REPS_OUT=1 rockfish/oc_bundle.slurm
python scripts/collect_oc.py track_s_binary_pilot --host local --remote $J
# selection at any budget from the same results (REPS_OUT=1 above keeps the scores; --r2-step retunes R2 from them)
python scripts/calibrate_oc.py track_s_binary_pilot --cap 0.05 --slack-fraction 0.2 [--r2-step 0.001]
# freeze, certification and evaluation bundle (a new job folder C per budget, with its N(c)), run with the same MAP cache
python scripts/certify_calibration.py specs track_s_binary_pilot track_s_binary_pilot_cert --out $C/specs --caps 0.05 \
    --slack-fraction 0.2 --reps 500 --eval-reps 500 --map-cache $J/map_cache.rds [--experiment repeated] [--r2-step 0.001]
sbatch --array=1-<tasks> --export=ALL,SPECS=$C/specs/specs.jsonl,OUT_DIR=$C,PER_TASK=2,MAP_CACHE=$J/map_cache.rds,REPS_OUT=1 rockfish/oc_bundle.slurm
python scripts/collect_oc.py track_s_binary_pilot_cert --host local --remote $C
python scripts/certify_calibration.py report track_s_binary_pilot_cert
# one simultaneous family over the budgets certified in separate grids
python scripts/certify_calibration.py claims <cert grid 0.025> <cert grid 0.05> <cert grid 0.08> --out <grid>
```
