# Fair-start benchmark, participant-level track: generator options and reference estimators

Status: built and smoke-tested 2026-10-31; no grid, no calibration. The protocol itself is `docs/design/BENCHMARK_PROTOCOL.md`
(its sections 3 and 7 are what this note implements). Code: `src/dynborrow/sim/participants.py` (generator),
`engines/R/28_engine_adjusted_regression.R` (reference estimator ADJ_REG), `engines/R/81_benchmark_decisions.R` and
`engines/exec/simulate_participant_level.R` (failure counting), `scripts/smoke_track_p.py` (smoke runs), results in
`examples/oc_full/track_p_smoke_v1/`. Tests: `tests/test_track_p.py`, `engines/tests/testthat/test-adj-reg.R`.

## 1. What is new, and what did not change

The new options live in a subclass, `BenchmarkScenario(ParticipantScenario)`. Every existing scenario is a
`ParticipantScenario` instance, so its code path, random-number stream, truth dictionary and `asdict()` (which the
existing drivers write into their specs) are untouched by construction. A `BenchmarkScenario` with every option at its
default draws exactly the records of the same `ParticipantScenario` (tested for all ten named scenarios). The regression
check before the push compared the parent commit's code with the new code on every existing dataset, the 200 + 40 task
specifications, histories and replicates of `covariate_calib_v1`, the 62 cells of `run_oc_ps_sam.py`, and three runs of the
R simulator: section 9 has the result.

Units of the existing `ext_shift`, stated because they were found confusing (unchanged): the external means of x1 and x2
move by `ext_shift` current-trial SDs; the external prevalences of x3 and x4 move by `ext_shift` on the logit scale
(prevalence 0.4 with `ext_shift` 0.5 becomes 0.524). `outcome_drift` is added to the external linear predictor (logit scale
for binary, outcome units for continuous).

## 2. Generator options (`BenchmarkScenario`)

All options are off at their defaults. z1 = (x1 - current mean of x1) / current SD of x1.

| option | meaning | notes |
|---|---|---|
| `hidden_beta`, `hidden_ext_shift` | hidden covariate U (column x5): current U ~ N(0, 1), external U ~ N(`hidden_ext_shift`, 1), independent of the observed covariates within each source; `hidden_beta` is its outcome coefficient | U exists, and n standard normals are drawn per source after x1..x4, only when `hidden_beta` != 0. At a fixed `hidden_beta` every shift shares random numbers, and the current trial is identical across shifts |
| `drift_x1` | external-only term `drift_x1` * z1 on the linear predictor | the residual drift then varies with x1; on the identity link its average over the current population is unchanged |
| `gamma_x1` | treatment-arm term `gamma_x1` * z1 | treatment effect modified by x1; on the identity link the marginal effect in the current population stays `gamma`; on the logit link the smoke solves `gamma` for a marginal null |
| `ext_x1_mix = (w, shift, scale)` | external x1 ~ (1 - w) N(m, s^2) + w N(m + shift x current SD of x1, (scale x s)^2), (m, s) from `ext_shift` / `ext_scale` | true PS log odds nonlinear in x1 (log of a mixture) |
| `ext_x1_x3_dep` | external only: logit P(x3 = 1 given x1) = a + dep x (x1 - m) / s, with a solved so that the external marginal prevalence of x3 stays the one `ext_shift` gives | true PS log odds gain an x1-by-x3 interaction and nonlinear x1 terms; current x3 stays independent of x1 |

**The hidden covariate is withheld completely.** `simulate_participants` drops x5 unless `include_hidden=True` (tests
and oracle checks only); the CSV, `participant_level.columns.covariates` and the aggregate view never contain it. The
alternative, a CSV column the dataset schema does not list, was rejected: anything in the file can be picked up (a
method reading every numeric column, or the agent, which reads column names), and the dataset hash covers the file.
The scenario's parameters, including `hidden_beta` and `hidden_ext_shift`, are written to `provenance.generator`, which
is the truth side of every synthetic dataset (as `outcome_drift` already was): the agent's `describe_dataset` never
returns provenance and no engine reads it.

**One knob for the shape of the drift.** With U independent of X, "U's external mean rises by s per unit of z1" is
exactly `drift_x1` = `hidden_beta` x s on either link (substitute U = mean + s z1 + e into the linear predictor). So
`drift_x1` covers both the constant-drift family and a hidden covariate whose external mean depends on x1. A genuinely
different mechanism would need a source-specific conditional variance or a nonlinear U-X relation; not added.

**What the hidden covariate is and is not.** On the identity link, a hidden mean shift gives m_E(x) - m_C(x) =
`hidden_beta` x `hidden_ext_shift` for every x: indistinguishable from a constant drift, plus extra outcome variance.
On the logit link, integrating a prognostic U gives a logistic-normal response, outside the main-effects logistic outcome
model the references fit, and a drift whose size varies with x. The hidden family is therefore a distinct challenge on
binary endpoints and a mechanism label on continuous ones (protocol section 7.3 should say so).

### True propensity score under misspecification

For a sample of n_cur current and n_ext external records, the probability that a record with observed covariates x is a
current one is

    logit e(x) = log(n_cur / n_ext) + log f_C(x) - log f_E(x),

f_s(x) = f_s(x1) f_s(x2) P_s(x3 given x1) P_s(x4), with f_E(x1) the mixture under `ext_x1_mix` and P_E(x3 given x1) the
dependence above (`true_ps_logit`, `source_log_density_ratio`). Under the mixture the log ratio is the log of a mixture
density, nonlinear in x1; under the dependence the x3 term is x3 (logit p3_C - a - dep t) + log(1 + exp(a + dep t)), t
the standardized x1. Every method keeps fitting a main-effects logistic PS. Note that unequal spreads (`ext_scale` != 1,
as in the existing poor_overlap scenario) already make the true log odds quadratic in x1 and x2. The three PS methods fit
on different samples, so the same x has different PS values in each: PSCL and ADJ_REG on all current participants
(n_cur = 150 here), PS_SAM on the current controls only (n_cur = 50); at balance with 300 external controls those
correspond to 1/3 and 1/7, so PS_SAM's absolute trimming thresholds act differently.

Suggested strengths (Codex's design round; used in the smoke): mixture (0.35, 1.5, 1): the external density is at least
0.65 times the current one, so the true transport weights are bounded by 1/0.65; dependence 1.0: the conditional x3
probability ranges from about 0.1 to 0.8 over x1 = -2..2 SD without becoming deterministic. Whether a setting is
*materially* misspecified is shown by the smoke's diagnostics (section 7): the error of the fitted PS against the true
log odds, and the balance of x1^2 and x1 x3 after weighting.

## 3. Residual drift (stored as truth)

    m_s(x) = E[Y(0) | X = x, S = s], integrating the hidden covariate over its distribution in source s;
    d = E_{X | S = C}[ m_E(X) - m_C(X) ] / s_C,

positive when the external controls do better than current controls with the same observed covariates. s_C is the SD of
the current-control outcome: continuous sqrt(sigma_e^2 + Var_C(beta'x) + hidden_beta^2) (closed form), binary
sqrt(p_C (1 - p_C)) at the current-control marginal rate (integrating U does not change the Bernoulli variance formula).
Within an option the current population is fixed, so s_C is fixed and d moves only through the external side.

- Continuous: d = (`outcome_drift` + `hidden_beta` x `hidden_ext_shift`) / s_C exactly. Binary: Gauss-Hermite quadrature in
  x1, x2 and U (60 nodes each; x1 per mixture component) and exact sums over x3, x4. The values at 40 and 90 nodes agree
  to 1e-10 in the four test scenarios, and a 300,000-draw paired Monte Carlo agrees within 4 Monte Carlo SEs (tests).
- Stored under `provenance.truth.residual_drift` (and returned by `scenario_truth`): d, s_C, the shape (SD over the
  current covariate distribution of (m_E - m_C) / s_C, computed after integrating U), E_{X|C}[m_E(X)] (the external
  controls transported to the current population) and the current-control mean.
- m_E(x) depends only on U's external distribution and the drift terms, never on the external covariate distribution. So
  every pure covariate-shift scenario (`ext_shift`, `ext_scale`, mixture, dependence) has d = 0 and shape 0: the
  no-unmeasured-confounding case. A zero average d does not by itself mean conditional exchangeability, since positive and
  negative discrepancies can cancel: that is what the shape is for.
- Constant drift (`outcome_drift`) and hidden drift (`hidden_beta`, `hidden_ext_shift`) are separate families. d is
  computed for whatever is set, but a design never combines them into one budgeted d. `with_residual_drift(sc, d, via)`
  sets d by moving only `outcome_drift` or only `hidden_ext_shift`.

### The realized history (stored separately)

Each dataset of a `BenchmarkScenario` also stores `provenance.truth.realized_history`, oracle labels computed from the
history's observed covariates and outcomes and the true m_E (never from U):

| label | definition | reading |
|---|---|---|
| `mean_residual` (e_H) | mean over the history of (y - m_E(x)) / s_C | the history's outcome residual around its own population regression; E[e_H given the covariates] = 0 |
| `oracle_residual_shift` | d + e_H | a diagnostic label, not the discrepancy every method sees |
| `transported_residual` | sum r_i (y_i - m_E(x_i)) / (s_C sum r_i), r = f_C / f_E the true density ratio | the residual reweighted to the current covariate distribution |
| `mean_residual_sd_theory` | sqrt(E_E[Var(Y given X, E)] / n) / s_C | the SD of e_H over histories of this size |

e_H is not the whole sampling error of the history mean: writing mu_C = E_C m_C(X) and mu_{E->C} = E_C m_E(X), the
standardized raw history mean is (ybar_H - mu_C) / s_C = d + e_H + (mean_H m_E(X) - mu_{E->C}) / s_C, and the last term,
the history's covariate composition, is nonzero even under pure measured shift. Each method removes a different part of
it, so no single "realized drift" label applies to every method.

## 4. Feasibility (binary)

- Declared domain: every true marginal rate (current control, current treatment, external control, and the external
  controls transported to the current population) must lie strictly inside (0.02, 0.98) (`FEASIBLE_RATE`; a design
  restriction, not mathematics). `scenario_truth` of a `BenchmarkScenario` raises a ValueError naming each offending rate
  and its value; nothing is clipped.
- The legacy `ParticipantScenario` path gets no new check (a new exception there would change existing behaviour for
  callers with extreme scenarios); `check_scenario_feasible(sc)` applies the same check to any scenario on request.
  All existing binary scenarios lie inside the domain (0.116 to 0.809).
- The rate evaluator (`scenario_rates`) never raises, so root searches can pass through infeasible points; only the
  validator raises.
- `feasible_drift_range(sc, move)`: how far a drift can go before a rate leaves the domain. `move = "external"` moves
  `outcome_drift` (the residual-drift families; current fixed). `move = "current"` moves the current intercept by t and
  `outcome_drift` by -t, so the current population moves and the external one stays (the conditional stress designs; the
  model shares b0 across sources, so moving b0 alone would move the external controls too). It reports the logit-scale
  interval, the binding rate at each end, the drift on the risk scale (E_{X|C}[m_E] - p_C) and in SD units of the fixed
  reference SD sqrt(p_C (1 - p_C)) of the unshifted scenario. Balanced binary scenario: external move from -0.76 to +1.21
  SD (logit -3.68 to +4.68, both ends bound by the external rate); current move from +0.76 to -1.17 SD (bound by the
  current control rate below and the treatment rate above). The protocol's +-0.5 SD window is feasible there.

## 5. Reference estimators: ADJ_REG, one modular engine

Covariate-adjusted regression with g-computation. Each factor of the factorial ablation is a parameter of the same
estimator, so the matched references differ in one switch at a time:

| parameter | values |
|---|---|
| `adjust` | true: arm + every observed covariate (main effects); false: arm only |
| `external_weight` | a0 in [0, 1]: 0 = current trial only (no external record is read, no PS fitted); 1 = external controls appended with weight 1 and no study indicator (full pooling after adjustment); in between, a fixed power-likelihood weight |
| `ps_weight` | none, or odds: external controls also weighted by e / (1 - e) of a main-effects logistic PS of current-trial membership on all records, rescaled to mean 1, no trimming |
| `covariate_slopes` | fixed slopes per covariate (offset); only intercept and arm fitted. With the generator's beta this is the known structural slopes diagnostic |
| `interactions` | covariates that also enter as arm-by-covariate terms |

- Model: logistic (binary, `glm.fit` with quasibinomial so fractional weights give no warnings, convergence 1e-12) or
  linear (continuous, `lm.wfit`). g-computation: p_a = mean over all current participants of g(eta(x_i, arm = a)),
  effect = p_1 - p_0, the marginal effect in the current trial population.
- SE: first-order influence function, c_j = 1{j current} (h_j - hbar) / n_cur + G' A^-1 w_j s_j, with A the sum-scale
  weighted information, s_j the score and G the mean gradient of the g-computation contrast. Contributions are centred
  within the three sampling strata (current treated, current controls, external controls): the generator samples fixed
  numbers of each, and under pooling with drift the external scores have a nonzero mean that this design does not sample.
  This includes the covariate-distribution term of the g-computation and its cross term. It is asymptotic (no
  small-sample correction), treats the PS weights and their normalisation as fixed, and does not correct pooling bias: it
  measures uncertainty around the pooled estimator's own limit.
- Decision: one-sided Wald z-test of each rule (`frequentist_decisions`); the simulator's score is Phi(z), the same
  one-sided rule as PSCL's Wald form. A separating logistic fit, a rank-deficient model or a non-positive SE gives no
  decision (counted under both conventions, section 6).
- Register: `methods.yaml` entry ADJ_REG 1.0, status ready, endpoints binary and continuous, `audience: benchmark`.
  `MethodRegister()` skips benchmark entries, so the dashboard, the agent's `list_methods` and the gates see exactly the
  register they saw before; `MethodRegister(include_benchmark=True)` loads it (drivers, tests). The R dispatcher runs it.
- Validation (tests): continuous trial-only equals the ANCOVA arm coefficient with the stratum-centred sandwich written
  out by hand; binary equals a hand-written Newton-Raphson fit with a numerical-derivative delta method for weights 0,
  0.4 and 1; unadjusted trial-only is the crude difference with the unpooled Wald SE; external outcomes are not read at
  weight 0; PS odds weights, known slopes and interactions equal their `glm` counterparts; inconsistent settings are
  refused with a clear message.

### How the protocol's references map onto it

| protocol item | configuration (smoke config id) |
|---|---|
| (a) covariate-adjusted trial-only analysis; this track's R2 family | `adjust` true, a0 = 0 (`adj_trial`). R2 at each error budget is whatever the protocol's selection returns from this analysis's threshold ladder (selected on screening replicates, frozen, then certified; a failure is reported as uncertified), never assumed to be the 0.975 rule. The ladder needs no extra fits: the per-replicate decision score Phi(z) is stored at 12 significant digits with `benchmark_outputs` (with estimate, interval and SE, so z is recoverable), and any threshold is applied afterwards. No ladder or selection is defined in this task |
| (b) covariate-adjusted full borrowing | a0 = 1, no study indicator (`adj_pool`); with PS weighting `adj_pool_psw` |
| unadjusted counterparts (the other margin of the factorial) | `unadj_trial`, `unadj_pool` |
| (c) oracle adjustment diagnostic | built as the known structural slopes diagnostic (`known_slopes_pool`): the generator's coefficients fixed, intercept and arm fitted. On the logit scale with a hidden covariate these are not the slopes of m_s(x) (integrating U changes the response curve), and it does not represent `drift_x1` or `gamma_x1`, so it is not an oracle outcome adjustment |
| effect heterogeneity | `adj_trial_x1`, `adj_pool_x1` (arm-by-x1 term) |

Not built, with the reason:
- **Oracle PS.** The true PS needs only the observed covariates (`true_ps_logit`), so withholding U is not the obstacle.
  The obstacle is that an engine receives a dataset, which has no field for a per-record weight or score; it would need
  a sidecar column the schema lists (and the dataset hash then covers truth), or a driver-side estimator outside the
  dispatcher. The smoke reports the oracle-PS balance as a diagnostic instead (section 7).
- **Oracle outcome adjustment** in the strict sense: an offset g^-1(m_C(x)) from the integrated response would need the
  generator's m_C on the engine side, the same problem as above.
- **A dynamic borrowing weight inside the modular estimator** (for example a test-then-pool or empirical-Bayes weight on
  the adjusted discrepancy): the modular estimator has fixed weights only; the dynamic mechanisms exist as packaged
  methods (PSCL, PS_SAM), which belong to the policy layer.
- **Propagating PS-estimation uncertainty** (stacked estimating equations): not done, as in PSCL and PS_SAM.

## 6. Failure handling (undefined decisions)

Two conventions exist. `sim_summarise` (used by both simulators) reports `rejection_rate` over the replicates whose rule
could be evaluated: fitted, with a finite decision score; `metric_n` lists the exceptions. `scripts/calibrate_oc_covariate.py`
converts to "every replicate counts, an undefined decision is not rejected" when it collects. With the spec field
`benchmark_outputs: true`, `simulate_participant_level.R` now reports both for every configuration
(`R/81_benchmark_decisions.R`): `decisions`, `no_decision` (failed fits plus undefined rules), `rejection_rate_defined`,
`rejection_rate_all_replicates` with its MC SE, and the paired difference against the reference configuration under the
every-replicate convention, with an MC SE computed directly from the paired 0/1 differences over all replicates (not the
both-defined SE that the collector keeps today). It also reports `mean_effect_se` (posterior SD or frequentist SE, so
reported and empirical SEs can be compared for frequentist engines too), and the per-replicate table gains `effect_se`
at 12 significant digits. `reference_config` chooses the paired reference (default NO_BORROW as before). Without these
fields the output is exactly what it was. The summary-level simulator (`R/80_simulate.R`) is not changed here; it
already records `fitted`, `failed` and `metric_n`, from which the every-replicate rate follows.

## 7. Smoke

Purpose: show that each option runs end to end and that the truth, the stored d and the realized replicates agree. Not a
grid, not a calibration, not a ranking: 200 replicates give an MC SE of about 0.011 at a rejection rate of 0.025.
Design (declared in `scripts/smoke_track_p.py` before running): history redrawn in every replicate, so the population d
is the right label; current population fixed within an option, drift created on the external side; null effects (the
effect-modifier option solves `gamma` for a marginal risk difference of 0); common random numbers across an option's
points. 100 treated, 50 current controls, 300 external controls; base models of the PSCL family. Code revision ad43cca,
13 array tasks of about one minute each (the first run, from 47fc538 before the code-review fixes, gave identical
numbers).

| option | points | strength |
|---|---|---|
| hidden covariate, binary | d = 0, -0.25 (via `hidden_ext_shift`) | `hidden_beta` 1 (logit), `ext_shift` 0.5 |
| hidden covariate, continuous | d = 0, -0.25 | `hidden_beta` 3, `ext_shift` 0.5 |
| drift shape, continuous | constant d = -0.25; the same d with `drift_x1` = 0.25 s_C; `drift_x1` = 0.25 s_C with d = 0 | `ext_shift` 0.5 |
| effect modifier, binary | d = 0, -0.25 (via `outcome_drift`) | `gamma_x1` 0.5 (logit), `gamma` solved, `ext_shift` 0.5 |
| mixture misspecification, binary | d = 0, -0.25 | `ext_x1_mix` (0.35, 1.5, 1) |
| x1-x3 dependence, continuous | d = 0, -0.25 | `ext_x1_x3_dep` 1, external x3 prevalence kept |

Configurations on the same replicates: NO_BORROW; PSCL A = 0 and 5; PS_SAM (delta 0.2 s_C, trim [0.01, 0.99], prior odds
0.3); ADJ_REG adjusted trial only (the paired reference), unadjusted trial only, adjusted and unadjusted full pooling,
adjusted full pooling with PS odds weights, known structural slopes with full pooling, and adjusted with an arm-by-x1 term
(trial only, full pooling). Files: `smoke_summary.csv` (156 rows: point x configuration, both failure conventions, bias,
RMSE, empirical and reported SE, coverage, seconds per fit), `smoke_checks.csv` (13 rows: truth against realized values,
PS diagnostics, times), `smoke_reps.csv.gz` (31,200 rows: every replicate x configuration with its estimate, interval,
decision score and SE, so decisions at any threshold and paired gains can be recomputed without refitting).

**Consistency (the purpose of the smoke).**
- Realized means of the current treated, current controls and external controls over the 200 replicates agree with the
  truth: the largest |z| over the 39 comparisons is 1.99.
- The history mean residual e_H averages 0 (|z| at most 2.0) with an SD within 7% of its theory in every point (for
  example 0.0583 against 0.0558, 0.0488 against 0.0502); d + e_H averages to d (for example -0.2576 at d = -0.25).
- The misspecification is material where it should be and absent elsewhere. RMS error of the fitted main-effects PS
  against the true log odds: 0.21 in every correctly specified point (estimation noise), 0.41 under the mixture, 0.48
  under the dependence. Balance after odds weighting with the fitted PS versus the true PS: mixture, x1^2 SMD 0.31
  against 0.014; dependence, x1 x3 SMD 0.32 against 0.003 (other options at most 0.01 either way).
- No failed fit and no undefined decision in 31,200 fits, so the two failure conventions coincide here; the counting
  itself is tested on constructed cases.

**What the options do to the methods (orientation only, 200 replicates).** Type I error, every replicate counted:

| point | NO_BORROW | PSCL A = 5 | PS_SAM | ADJ_REG trial | ADJ_REG pool | ADJ_REG pool + PS odds | known slopes pool |
|---|---|---|---|---|---|---|---|
| hidden, binary, d 0 / -0.25 | 0.030 / 0.030 | 0.030 / 0.030 | 0.035 / 0.055 | 0.040 / 0.040 | 0.030 / 0.490 | 0.030 / 0.530 | 0.040 / 0.575 |
| hidden, continuous, d 0 / -0.25 | 0.035 / 0.035 | 0.040 / 0.045 | 0.040 / 0.200 | 0.040 / 0.040 | 0.040 / 0.590 | 0.030 / 0.580 | 0.040 / 0.660 |
| shape: constant d -0.25 / shape d -0.25 / shape d 0 | 0.020 (all) | 0.040 / 0.040 / 0.025 | 0.185 / 0.165 / 0.030 | 0.025 (all) | 0.595 / 0.440 / 0.000 | 0.585 / 0.560 / 0.015 | 0.630 / 0.215 / 0.000 |
| effect modifier, d 0 / -0.25 | 0.010 / 0.010 | 0.030 / 0.045 | 0.020 / 0.030 | 0.025 / 0.025 | 0.040 / 0.570 | 0.025 / 0.535 | 0.025 / 0.620 |
| mixture, d 0 / -0.25 | 0.020 / 0.020 | 0.025 / 0.040 | 0.030 / 0.055 | 0.040 / 0.040 | 0.030 / 0.530 | 0.025 / 0.555 | 0.040 / 0.580 |
| dependence, d 0 / -0.25 | 0.030 / 0.030 | 0.030 / 0.045 | 0.050 / 0.175 | 0.015 / 0.015 | 0.010 / 0.610 | 0.010 / 0.615 | 0.015 / 0.605 |

- d = -0.25 is the harmful direction (external controls worse), so full pooling biases the effect upward by about the
  external share of the drift: binary +0.104 against 0.86 x 0.25 x 0.49 = 0.105 expected; continuous +1.68 against
  0.86 x 0.25 x 7.7 = 1.65. Trial-only analyses are unaffected, PSCL at A = 5 barely, PS_SAM moderately on continuous data.
- Shape at the same average drift changes the bias of pooling: at d = 0 with a shape, unweighted adjusted pooling is
  biased (-0.24; unadjusted -1.52; known slopes -0.75) because the drift's average over the *external* covariates is not
  0, while PS-weighted pooling, which averages over the current covariates, is not (+0.005). At d = -0.25 the known-slopes
  bias halves with the shape (0.78 against 1.53). This is the trimming-and-weighting effect the protocol wanted visible.
- ADJ_REG's reported SE matches the empirical SD (ratio 0.91 to 1.05 over 104 configuration-points); trial-only coverage
  0.93 to 0.965.

**Cost ledger (first rows).** Median seconds per fit, binary and continuous pooled: ADJ_REG 0.0071, NO_BORROW 0.032,
PS_SAM 0.033 (binary 4,000 posterior draws; continuous exact), PSCL 0.081. Per point (200 replicates x 12
configurations): generation 0.7-0.9 s, checks 0.9-1.3 s, fits 58-70 s end to end on one core.

## 8. Decisions and defaults chosen in this task

- New options in a subclass (byte-for-byte reproduction by construction); the hidden covariate withheld completely.
- Hidden covariate: unit variance in both sources, independent of the observed covariates, exists only when its
  coefficient is nonzero; the shape of the drift through one knob, `drift_x1`.
- Standardization of `drift_x1` and `gamma_x1` by the current x1 distribution.
- The dependence option keeps the external marginal prevalence of x3 (intercept solved), so `ext_shift` keeps its meaning.
- s_C for binary at the current-control marginal rate of the population; fixed within an option.
- Feasibility domain (0.02, 0.98), open, on four rates, enforced on the benchmark path only; evaluator and validator kept
  apart.
- ADJ_REG: one method id with switches; HC0-type influence-function SE centred within strata, no small-sample correction;
  PS on all current and external records, odds weights rescaled to mean 1, no trimming; a separating fit gives no
  decision; register `audience: benchmark`, status ready.
- Simulator: new outputs only on request (`benchmark_outputs`, `reference_config`).
- Smoke: 200 replicates, d in {0, -0.25} (the harmful direction, half the protocol window), null effects, the strengths
  in section 7, PS_SAM at delta 0.2 s_C (population s_C), trim [0.01, 0.99], prior odds 0.3, the plan's vague component
  (roughly the calibrated choices of covariate_calib_v1, not recalibrated), PSCL at A = 0 and 5, `adj_trial` as the
  paired reference.
- No selection code was written in this task; the error budget enters only through the post-hoc threshold ladder of R2,
  which takes any budget.

## 9. Design reviews

**Self-review 1 (definitions against the protocol).** The protocol asks for d over the current covariate distribution
with the hidden covariate integrated within each source and the current population fixed: implemented as such, the
current side is never recentred (`with_residual_drift` moves only external parameters). Found: on the identity link the
hidden family equals constant drift plus variance; recorded in section 2 instead of adding a knob that cannot change
that. Found: `move = "current"` must move `outcome_drift` in the opposite direction, because b0 is shared.

**Self-review 2 (reproduction).** Every existing driver writes `asdict(scenario)` into its spec and the collectors compare
specs with stored results, so adding fields to `ParticipantScenario` would have broken the collection of
covariate_calib_v1 even with identical numbers: hence the subclass. Checked the linear predictor's floating-point order
so that options at zero add exact zeros (records identical, tested). Found that the committed binary example JSONs
predate the continuous endpoint's `outcome` and `sigma_e` fields and differ from what the code at HEAD writes, before
and after this change; the test names that difference explicitly.

**Self-review 3 (uncertainty and decisions).** The g-computation SE must include the covariate-distribution term; the
continuous trial-only case reduces to HC0 of the arm coefficient (closed-form test). A decision undefined by the engine
(no positive SE) must reach the simulator as "no decision", not as a failure that loses the estimate: the engine returns
estimates without a decision and a warning. The PS-diagnostics reader of the simulator expects a trimming block; ADJ_REG
reports one (no trimming) instead of the reader being changed.

**Regression check (before the push).** The parent commit's code, unpacked next to the new code, and the new code each
wrote: the six committed participant-level example datasets (CSV and JSON), the 200 task and 40 validation-task
specifications of covariate_calib_v1, its four fixed histories, three replicates of every one of its scenarios, and the
specification, first replicate and truth of each of the 62 cells of `scripts/run_oc_ps_sam.py`: 562 SHA-256 hashes, all
identical. Three runs of `engines/exec/simulate_participant_level.R` (a PSCL task and a PS_SAM task of covariate_calib_v1 with
the fixed history, 12 replicates each, and a continuous PS_SAM cell, 8 replicates) gave JSON identical apart from timing and
commit fields, the same result keys, and byte-identical per-replicate tables.

**Codex design round (2026-10-31, read-only, before any run; full text in the session's notes).** Main points and what
changed:
1. d and s_C right; e_H is only the outcome-residual part of the history's error, so `d + e_H` is renamed the oracle
   residual shift, the decomposition above is documented, and a transported residual with the true density ratio is
   added. Shape must integrate U before squaring (already so).
2. U independent of X is enough for the smoke; `drift_x1` covers U-on-x1 dependence (equivalence documented).
3. Both misspecification mechanisms work, but the dependence option changed the meaning of the x3 prevalence: the
   intercept is now solved to keep the marginal prevalence. Suggested strengths adopted. Oracle PS does not need U; the
   real obstacle is the dataset interface (section 5).
4. Influence-function SE: call it asymptotic, centre within the fixed-count sampling strata (adopted), say that PS
   uncertainty is not propagated and that the sandwich does not correct pooling bias; add an arm-by-x1 option (added);
   the oracle label was wrong on the logit scale with U (renamed known structural slopes).
5. One method id is right, but `validation_pending` would still change the agent's `list_methods` (it lists excluded
   methods): solved with the `audience: benchmark` field. Store full-precision scores and allow a declared reference
   configuration (both added, on request).
6. Do not put the feasibility guard on the legacy path (moved to the benchmark path, with an explicit validator); keep
   evaluator and validator apart; adding simulator fields unconditionally breaks byte-identical JSON (gated).
7. Smoke: null effects must be solved, not assumed, under effect modification (done); the shape option needs a
   same-d, zero-shape comparison (the shape option has three points); exercise `adjust = false`, `ps_weight` and PSCL
   A = 0 (added); measure nonlinear imbalance and true-versus-fitted PS (added); check quadrature convergence and the SD
   of e_H, not only means (added to the tests and the smoke); exercise undefined decisions with constructed cases (R test).

**Codex code review (2026-10-31, `codex review` against main).** Three findings, all fixed with tests: (1) under a strong
x1-x3 dependence a quadrature cell's covariate weight rounds to 0 and a per-cell average over U divided by it, writing
NaN into the dataset JSON: per-cell averages now skip zero-weight cells, the density ratio takes log P(x3 given x1) from
the logit, and the quadrature uses an overflow-free logistic (the record draws keep the original one); (2)
`with_residual_drift` searched a fixed bracket in raw units, so a valid target could be refused: continuous drift is now
set in closed form, binary drift with a doubling bracket; (3) the smoke collector compared configuration ids only: it now
compares methods, parameters, execution settings and replicate counts, as the other collectors do. The smoke was then
rerun from the fixed revision (the results above are from it).

## 10. How to run

    # a scenario and its truth
    from dynborrow.sim.participants import BenchmarkScenario, scenario_truth, with_residual_drift, feasible_drift_range
    sc = with_residual_drift(BenchmarkScenario(ext_shift=0.5, hidden_beta=1.0), -0.25, via="hidden_ext_shift")
    scenario_truth(sc)["residual_drift"]["d"]          # -0.25
    feasible_drift_range(sc, move="external")

    # the smoke (Rockfish, from the checkout root)
    sbatch --array=0-12 --time=01:00:00 --export=ALL,SCRIPT=scripts/smoke_track_p.py,OUT_DIR=<dir>,REPS=200 rockfish/oc_ps_sam.slurm
    .venv/bin/python scripts/smoke_track_p.py collect <dir> 200

    # ADJ_REG in any participant-level spec: {"config_id": "adj_trial", "method_id": "ADJ_REG", "params": {}}, plus
    # "reference_config" and "benchmark_outputs": true in the spec of engines/exec/simulate_participant_level.R

## 11. Points in the protocol that need changing

- Section 7.3 should say that on the identity link a hidden covariate independent of the observed ones is a constant
  drift plus extra variance; the hidden family is a distinct challenge only on the logit link or with a drift shape.
- "The realized history's sampling error" has no method-free definition: the labels in section 3 are oracle
  diagnostics, and the history's covariate composition is removed differently by each method.
- Oracle PS and oracle outcome adjustment cannot run through the dispatcher without a schema field for per-record oracle
  quantities; decide whether that is worth it, or keep them as driver-side diagnostics.
- The attribution layer's dynamic-weight factor does not exist in the modular estimator; the attribution experiment can
  toggle adjustment, external outcomes and PS weighting, and dynamic weighting is compared only at the policy layer.
- A narrower external spread (poor_overlap) gives density-ratio weights of infinite variance; any oracle-weighted
  diagnostic there needs trimming or a bounded design.
