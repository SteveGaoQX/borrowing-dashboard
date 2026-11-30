# Joint tuning grids (binary endpoint): design

Every borrowing method's tuning parameters are explored jointly, not one at a time: for each method, history and current
control size, every combination on a declared grid is simulated, and the summary is the method's empirical frontier of
worst type I error against power, the power it buys within a type I budget, what it costs when the history is better
than the current control, and how much it borrows and how fast it backs off as the history drifts away. The
one-parameter ladders of `DESIGN.md` and `docs/design/BENCHMARK_TRACK_S_BINARY.md` are unchanged; the joint grids sit
beside them.

Decisions for the binary runs (Steve):
- drift is set in percentage points of the control rate, not in SD_REF units;
- the pilot uses a dense grid of drifts; later formal runs use fewer points;
- the two directions are reported separately: on the left (history worse) the cost is the rise in type I error, on the
  right (history better) the cost is lost power, and both are reported;
- windows are symmetric;
- budgets: +2.5 and +5 points are the primary read-offs, side by side; +1 point is an extra column;
- every method is measured against one shared baseline, no borrowing (no_borrow: Beta(1, 1), the 0.975 rule) at the same
  drift: the type I rise, the power gain and loss, the budgets, the frontier lists and the heat maps. A method's own
  zero-borrowing end that is another analysis (test-then-pool at alpha 1, the current-only Wald test; the commensurate
  model without the external data) is only a diagnostic: measured from its own end, test-then-pool looks cheap, but its
  Wald never-pool end is already 2 to 7 points above no borrowing at n_c = 20, so that comparison is not like for like.

Code: `src/dynborrow/sim/track_s_binary.py` (grids, scenarios, seeds), `scripts/make_oc_grid.py --joint` (screening
bundle and cost estimate), `engines/R/80_simulate.R` (borrowed patients), `joint_summarize.py` (summaries, heat maps,
frontier lists), `scripts/certify_calibration.py frontier-specs` (certification bundle).

## Scenarios (common-rate family)

| | |
|---|---|
| histories | homog3 (3 x 100 at 0.30), hetero3 (3 x 100 at 0.25 / 0.30 / 0.35), single1 (1 x 300), homog5 (5 x 60 at 0.30), hetero5 (5 x 60 at 0.25 / 0.275 / 0.30 / 0.325 / 0.35); the five-study designs have the three-study designs' 300 patients and range of study rates, so they differ in the number of studies only. Realised histories from the history bank (K = 30 per design); the first k = 2 of each by default |
| control rate | population pooled rate 0.30 in every design |
| drift | in percentage points of the control rate: p_c = anchor - d / 100 at d = 0, +-2.5, +-5, +-7.5, +-10, +-15, +-20 (13 drifts, the pilot's dense grid); d is the history's advantage in the good direction: positive = the history's rate is higher than the current control's, negative makes borrowing favour the treatment |
| effect | 0.4 SD_REF = 18.33 points (risk difference 0.183), at every drift |
| cells | the null and the effect at all 13 drifts: 26 per history and n_c, so power is known on both sides |
| anchor | the realised pooled rate of the history (conditional experiment, the default) or the population rate (repeated) |
| current trial | n_c = 20 or 50 controls, 2 n_c treated; decision: posterior probability of a positive risk difference > 0.975 (test-then-pool: one-sided 0.025) |
| replicates | 500 per cell in screening |
| seeds | the screening stream with the calibration bundle's seeds: drift 0 is the same scenario, with the same datasets, as in every other grid of that history |
| domain | every true rate strictly inside (0.02, 0.98); at the realised anchors of all 150 bank histories (both experiments) the grid's control rates run from 0.027 to 0.57 and its treatment rates up to 0.753, so no scenario is refused |

The drifts against the effect (Steve phrased them as about 1/8, 1/4, 3/8, 1/2, 3/4 and 1 effect, 2.3, 4.6, 6.9, 9.2, 13.7
and 18.3 points, rounded to the grid):

| drift (points) | 2.5 | 5 | 7.5 | 10 | 15 | 20 |
|---|---|---|---|---|---|---|
| / effect (18.33) | 0.136 | 0.273 | 0.409 | 0.546 | 0.818 | 1.091 |
| about | 1/8 | 1/4 | 3/8 | 1/2 | 3/4 | 1 |

`--drift-scale sd` keeps the earlier SD-unit grid (the 9 null drifts -0.5 .. +0.5 SD_REF, that is +-22.9 points in
steps of 5.7, and the effect at drift 0 only), whose summaries are described below.

### Rare-event family (`--family rare`)

| | |
|---|---|
| histories | single1r (1 x 600), homog3r (3 x 200), hetero3r (3 x 200 at p0 x 0.75 / 1 / 1.25), each at p0 = 0.05 and 0.10: six designs (`single1r_p05` .. `hetero3r_p10`), K = 30 histories each, every window and both stress points available |
| drift | on the log-odds scale: logit(p_c) = logit(anchor) - drift x ln 4. The drift coordinate keeps the SD-unit grid's points, so the window -0.5 .. +0.5 is an odds ratio of 2 .. 1/2 between the anchor and the current control (G and the stress points +-0.75 likewise); the specs record the log-odds drift (`drift_log_odds`) |
| effect | the risk difference that gives 50% power without borrowing at n_c = 50 (n_t = 100) under the 0.975 rule, by the normal approximation for the one-sided unpooled Wald test: 0.0911 at p0 = 0.05 and 0.1158 at p0 = 0.10 (79% power at n_c = 100 by the same approximation), at drift 0 |
| units | sd_ref = sqrt(p0 (1 - p0)) (0.218 / 0.300) for the effect (effect_sd = RD / sd_ref: 0.418 / 0.386) and SAM's delta; v = p0 (1 - p0) for the commensurate prior; the power prior's a0 = patients / 600 |
| domain | every true rate strictly inside (0.005, 0.995): the common family's (0.02, 0.98) would refuse current-control rates of 0.013 that the family is for (an odds ratio of 1/2 from a realised rate of 0.025) |
| current trial | n_c = 50 or 100, 2 n_c treated |

The family is a property of each design. At these rates SAMprior clips its alternatives theta_h +- delta to
[0.01, 0.99], so the lower alternative is clipped for the larger deltas (from 0.2 SD at p0 = 0.05 for most histories,
from 0.35 SD at p0 = 0.10), and the weight's response to drift is asymmetric there. The robust MAP intercept prior
(N(0, 2^2) on the logit scale) carries more weight with rare events. The one-parameter ladders (`--calibration`) are set
in the common family's units and refuse the rare designs; the percentage-point scale is for the common family only.

## Parameters and what each knob does

"How much at most" is what a setting borrows when the current control agrees with the history; "how fast it backs off" is
how quickly that falls as the drift grows. Some knobs act on both; the table names the main role first.

| Method | Grid | How much at most | How fast it backs off | Zero-borrowing end | Settings |
|---|---|---|---|---|---|
| Power prior | a0 = m / 300 with m = 0, 1, 2, 3, 5, 8, 12, 20, 30, 50 borrowed patients | m: exactly m patients' worth | never: a fixed a0 borrows the same at every drift | pp_m0 | 10 |
| Full pooling | a0 = 1 (the other anchor) | all 300 | never | no_borrow | 1 |
| NPP | a0 ~ Beta(m c, (1 - m) c); prior mean m = 0.02, 0.05, 0.1, 0.2, 0.5 x concentration c = 2, 10, 50, 250 | m, the prior mean of a0 (about m x 300 patients when c is large) | c: a small c lets the data move a0 (away from 0 when they agree, towards 0 when they conflict); a large c holds a0 near m, close to a fixed power prior | no borrowing (m -> 0) | 20 |
| Robust MAP | tau ~ HalfNormal(s) on the logit scale, s = 0.125, 0.25, 0.5, 1 x robust weight w = 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9 | w (the MAP part's prior weight is 1 - w), and s: a smaller s gives a narrower MAP prior holding more patients | the posterior weight moves to the vague Beta(1, 1) part as the data conflict: sooner with a larger w, and sooner with a smaller s (a narrower MAP prior accepts a narrower range of rates) | rmap_w1 | 29 |
| SAM | delta = 0.05, 0.1, 0.2, 0.35, 0.5 SD x prior odds of no conflict q = 0.01, 0.03, 0.1, 0.3, 1, 3; pooled Beta informative part | q: the weight is 1 / (1 + R / q), so q sets the weight at agreement | delta: the weight falls as the observed rate moves about delta / 2 from the historical rate; a small delta also lowers the weight at agreement, so delta is not a monotone borrowing knob | no borrowing (q -> 0) | 30 |
| Discount prior | alpha = alpha_max x F(p_hat), F the Weibull cdf; alpha_max = 0.1, 0.25, 0.5, 1 x scale = 0.05, 0.1, 0.135, 0.2, 0.35, 0.6 x shape = 1, 3, 10 | alpha_max: at most alpha_max x 300 patients | the scale is the agreement probability p_hat at which alpha is 63% of alpha_max (a smaller scale keeps borrowing until a stronger conflict); the shape is how sharply alpha drops there (1 gradual, 10 almost a step); with shape 1 and a large scale alpha stays below alpha_max even at agreement | discount_amax0 | 73 |
| Commensurate | tau ~ Gamma(g, g / (T v)), v = 0.21, prior mean T v = T current-control patients' worth of logit-scale precision; T = 0.3, 1, 3, 10, 30, 100 x g = 0.3, 1, 3 | T (up to the history's own 300) | g: a small g gives a diffuse prior on tau (mode 0 when g <= 1), so the data can cut the link when they conflict; a large g holds tau near its mean and backs off slowly | commensurate_noext: the same model without the external data, tau fixed at 1 | 19 |
| Test-then-pool | alpha_test = 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9 x test = chi-square, Fisher | fixed: all 300 historical controls when it pools | alpha_test: a larger alpha rejects equality more easily and stops pooling at smaller drifts; Fisher's exact test is more conservative than the chi-square test, so it pools up to larger drifts | ttp_a1: never pools (the test is not used, so alpha 1 is run once); the current-only Wald test | 17 |
| No borrowing | the 0.975 rule and the trial-only threshold family 0.99 .. 0.88 in steps of 0.005 | none | none | no_borrow | 23 |

222 settings per design. The 300 historical patients in the table are the common-rate designs'; the rare-event designs
have 600 (a0 = m / 600, at most alpha_max x 600, and so on). The robust MAP prior is fitted once per history and tau
scale before the array runs (`prefit_specs.jsonl` holds one spec per history with one setting per scale;
`engines/exec/prefit_map.R`), and every scenario of that history uses the same MAP prior. Every setting is checked
against the method register's parameter schema (`MethodRegister.validate_params`) when the bundle is written and in the
tests.

Configuration ids name their values and are read back by `joint_parameters()`: `pp_m12`, `npp_m0.1_c50`,
`rmap_t0.25_w0.2`, `sam_d0.2sd_q0.3`, `discount_a0.5_s0.135_k3`, `commensurate_T10_g0.3`, `ttp_a0.2_fisher`, `nb_p0.95`,
`full_pool`, and the zero ends above. `joint_config(id, design)` rebuilds a setting from its id (the power prior needs
the design's total historical size).

## Pilot scope

`make_oc_grid.py --joint --methods pilot`: no borrowing at 0.975 with the trial-only threshold family (23 settings), full
pooling (1), the power prior (10), NPP (20), robust MAP (29), SAM (30) and test-then-pool (17): 130 settings. The
commensurate and discount priors are not in the pilot. Five common-rate designs x 2 histories x n_c 20 and 50 x 26
cells = 520 specs, 500 replicates each.

## Metrics (`joint_summarize.py`)

On the percentage-point scale (detected from the summary's `drift_scale`), per method x history x n_c x window, for every
setting. A window is symmetric, +-W points, W = 7.5, 15 and 20 by default (`--windows`); both sides include drift 0.

- **the budget check (primary)**: the two-sided same-drift paired rise, the largest t1_m(d) - t1_nb(d) over every grid
  drift d in [-W, W], both sides (`type1_rise`, its SE `type1_rise_se` and drift `type1_rise_drift`), and the setting's
  worst type I error over the window (`type1_worst`, `type1_worst_se`, `type1_worst_drift`). The budgets, the frontier,
  the tolerable drift and the window rules all use this definition.
- **left side, descriptive** (history worse, d = -W .. 0): `left_worst_type1` and where, `left_type1_rise` and where.
  Not used by any choice.
- **right side** (history better, d = 0 .. +W): the lowest power and where, and the largest power loss against no
  borrowing at the same drift (no borrowing minus the setting; negative when the setting gains power everywhere on that
  side).
- **power at drift 0** and its gain over no borrowing.
- **the whole grid, outside any window** (`grid_worst_type1` and `grid_worst_type1_drift` over +-20 points;
  `grid_lowest_power_right` and its drift over 0 .. +20; on an SD-unit grid the whole declared grid, whatever `--window`):
  kept for every setting, used for no ranking. Each needs every expected cell with a rate; otherwise it is empty and
  `grid_missing` lists the missing cells ("partial: the effect at +10").
- **the reference** is no borrowing at the same drift for every method; the differences are paired, from the simulator,
  whose default reference in every joint bundle is no_borrow. A setting against itself is 0 with SE 0. SAM and NPP reach
  no borrowing only in the limit, so no_borrow joins their settings as their zero end; pp_m0, rmap_w1 and discount_amax0
  give the no-borrowing decisions exactly.
- **the own-end diagnostic** (columns prefixed `diag_`, never the primary numbers): for test-then-pool and the
  commensurate prior, whose own zero ends (ttp_a1, commensurate_noext) are other analyses with their own error rates,
  the own end's absolute worst type I error and power (`diag_own_end_left_worst_type1`, `diag_own_end_power_drift0`) and
  the setting measured from it (`diag_left_type1_rise_vs_own_end`, `diag_power_gain0_vs_own_end`,
  `diag_right_power_loss_vs_own_end`, `diag_borrowed_drift0_vs_own_end`), paired because the percentage-point bundle
  lists the own ends as `paired_references`.
- **borrowed patients** at drift 0 and the **half-borrowing drift** on each side (below), in points.
- **frontier** per window: among the settings inside the realistic range (below), those no other complete setting
  dominates in (worst type I error over the window, power at drift 0); every frontier point is listed with its right-side
  power loss (`_joint_frontier_points.csv`).
- **robust MAP's tau scale and informative ESS**: robust MAP rows carry `tau_scale` and `informative_ess`, the ELIR ESS in
  patients of the MAP prior before robustification (it depends on the history and the tau scale only), read from the
  run's prefit report (`--map-priors map_priors.json`; empty without it). `label` names a setting where it has a name
  (`wow_mix50`).

Per method x history x n_c x window:

- **budget read-offs**, against no borrowing: the largest power gain over no borrowing at drift 0 among the method's
  settings inside the realistic range whose two-sided rise is at most +2.5 and +5 points (the primary read-offs, side by
  side in `_joint_budgets_wide.csv`), and +1 point as an extra column; each with the rise, the worst type I error over
  the window beside it, the left-side columns, and the chosen setting's right-side power loss and where (the long form,
  one row per budget, is `_joint_budgets.csv`). No budget is read against an own end.
- **heat maps** for the methods with two or more parameters, per window (by default the 15-point window,
  `--heatmap-windows`): the worst type I error over the window (both sides), the power at drift 0 and the right-side
  power loss; rows = the knob for how much at most, columns = the knob for how fast it backs off, the discount prior
  faceted by its Weibull shape.
- **frontier list**: up to 8 frontier settings per window with a worst type I error of at most 0.10, spread evenly in it
  from the lowest to the highest (both ends kept; with `--frontier-max 1` the one with the highest power at drift 0),
  with the screening run's MAP-prior digest (below).

## Tolerable drift (`<grid>_joint_tolerable.csv`)

Per setting x history x n_c x budget (+2.5 and +5 primary, +1 extra): the window widened from 0 one grid point at a time
(0, 2.5, 5, 7.5, 10, 15, 20 points; on an SD-unit or log-odds grid every declared drift, not only those inside
`--window`), stopping at the first half-width w at which the
check fails. `tolerable_w` is the last passing grid point, `first_failing_w` the first failing one; no interpolation.
`holds_to_grid_edge` when it never fails; `tolerable_w` is empty with the note "fails at drift 0" when it fails at once,
and a half-width with missing cells ends the scan (noted).

- **A, the primary check**: the two-sided same-drift paired rise over no borrowing at every grid drift in [-w, w]
  (`tolerable_rise`, `tolerable_rise_se`, `tolerable_rise_drift` at the last passing w; `failing_rise*` at the first
  failing one). The SE is the paired SE at the drift where the maximum is.
- **B, the check column**: worst-vs-worst, the setting's worst type I error over the window minus no borrowing's worst
  over the same window, with the pointwise SEs combined (`check_b_*`: its own tolerable and first failing w, its value
  and SE, both worsts and where). `b_picks_different_w` flags the rows where B would give another tolerable w than A.
  B can pass where A fails (the setting's worst sits at a drift where no borrowing is low, no borrowing's worst at
  another) and the reverse.
- the whole-grid columns above, `in_realistic_range`, `method_class`, `method_variant` and `window_role` (below).

Both checks are maxima over many drifts and the setting is chosen and reported on the same replicates, so the tolerable
windows are optimistic: a rise that only just passes at 500 replicates fails about half the time on fresh ones, and the
largest of many noisy paired differences is biased upwards for the method, downwards for the window. Read a tolerable
window with its `tolerable_rise_se`; it is a screening result to be certified on fresh replicates, not a guarantee.

## Realistic ranges and method classes (`realistic_ranges.yaml`)

Every bound and default is marked: "Steve" (his decision), "paper draft" (from the paper named in the comment, to be
checked), "draft" (a default chosen without a source, needed by the window rules), or "set by the use case".

| Method | Class | Range | Default |
|---|---|---|---|
| SAM | dynamic | prior odds >= 0.75 (Steve) | delta 0.2 SD, odds 1 (draft) |
| fixed power prior | static | none | a0 = 0.5 (Steve) |
| full pooling | static | none | - |
| test-then-pool | dynamic | alpha in {0.20, 0.10, 0.05, 0.01} (paper draft, Viele et al. 2014 section 2.3) | alpha 0.05, chi-squared (draft) |
| NPP | dynamic | a0 ~ Beta(1, b), b in {1, 5, 10} (paper draft, Ibrahim et al. 2015 Table 4): prior mean / concentration 0.5 / 2, 0.1667 / 6, 0.0909 / 11 | Beta(1, 1) (paper draft) |
| robust MAP | dynamic | robust weight 0.1 to 0.5 (paper draft; RBesT/JSS examples use 0.2); tau HalfNormal scale up to 1 (set by the use case) | tau HalfNormal(1), weight 0.2 (paper draft) |
| commensurate | dynamic | tau-tilde 20 to 100 (paper draft, Hobbs et al. 2012 Fig. 3) | T 100, Gamma shape 1 (draft) |
| discount prior | dynamic | none | bayesDP defaults: alpha_max 1, Weibull scale 0.135, shape 3 (draft) |

The class (Steve) says whether the amount borrowed responds to conflict: a static method (the fixed power prior, full
pooling) inflates type I error as fast as the drift grows, so its tolerable window says little about the dynamic ones.

- A setting outside its range keeps its rows (`in_realistic_range = False`) but enters no ranking: not the budget
  read-offs, the frontier, the frontier list or the window rules. A method's own zero end is always in range.
- Robust MAP's tau scale is set by the use case: tau = 0 (the pooled history with its full standard error, the WOW
  paper's Mix50) is the most informative end, HalfNormal(1) the conservative end, and neither is the only valid value.
  Robust MAP is read at each tau scale on its own (`method_variant` "tau_scale 1" etc.), with its informative ESS beside.
- tau-tilde is read as the commensurability precision on the logit scale, `tau_mean = T x v` (v = 0.21 at a rate of
  0.30, so T = 95 to 476); if Hobbs' tau-tilde means the grid's T, the entry should name T instead. Of the realistic
  points, NPP Beta(1, 5) and Beta(1, 10) and test-then-pool at alpha 0.01 are not in the joint grid.

## Window rules (`<grid>_joint_window_rules.csv`)

For a set of methods (`--recommend-methods`, default every borrowing method in the summary) and each history x n_c and
budget, candidate windows as data, without choosing one: the tightest and the median (lower median) of the tolerable
windows of the window-setting methods at their realistic defaults (`tightest_default`, `median_default`; tightest is
empty when a window-setting default holds no window), and a quarter and a half of the effect in the drifts' units
(`quarter_effect`, `half_effect`: 4.58 and 9.17 of 18.33 points; 0.1 and 0.2 of 0.4 SD on an SD-unit grid; on the rare
family's log-odds scale (`scale` logodds) the design's effect as a log odds ratio at its p0, logit(p0 + rd) - logit(p0),
in units of ln 4: 0.82 at p0 0.05), each also as the largest grid half-width inside it (`grid_window`). Under each
rule, every method's pick: its in-range setting with the largest power gain at drift 0 whose two-sided rise in the grid
window stays within the budget, with its power, rise, check B value, right-side loss and whole-grid worst type I error.

A default counts only when it is inside the realistic range for the design (commensurate T 100 at p0 0.05 has
tau_mean 4.75, outside 20-100): otherwise the method sets no window and its rows note "no in-range default". Only dynamic
methods set the window (`sets_window`); `--include-static` lets the static ones set it too. Static methods
still get their tolerable-drift rows (`window_role` "static: reported, not used to set the window") and their picks under
each rule. Robust MAP has one row per tau scale; only its default tau scale (HalfNormal(1)) sets the window. Steve
chooses the rule.

## Several summaries, one engine commit

`joint_summarize.py` reads one or more oc_summary files of the same scenarios (a run and its add-on): a cell two files
share (no_borrow) must agree in rate, replicates and paired difference, or the summary stops. Every output row carries
`engine_commit`, and `<grid>_joint_header.json` names it with the input files: the collector's `engine_commit` column,
or `--engine-commit` for rows that do not record one (the pilot ran on 711db47). Rows of two engine commits are never
summarised together (the decision probabilities are exact Beta-mixture probabilities from e48a535 on and 20,000 draws
before). `collect_oc.py` records `engine_commit` and `engine_commit_source` per Track-S row: the run's own record if the
engines write one, else `--engine-commit`, else the bundle's stamp; two that disagree stop the collection.

**Borrowed patients**: per replicate, `p (1 - p) / Var - 1 - (n_c + 2)`, with p and Var the posterior mean and variance
of the current control rate. A Beta(a, b) posterior has `p (1 - p) / Var = a + b + 1`, and the no-borrowing posterior
Beta(1 + x, 1 + n_c - x) has a + b = n_c + 2, so the value is 0 without borrowing, exactly a0 x the historical size for
the power prior and the size of the Beta with the same mean and variance for mixtures and MCMC posteriors (negative when
a conflict widens the posterior). Test-then-pool has no posterior; it is read through its Beta-equivalent prior updated
with the current data, which gives all or none of the historical patients. The simulator reports the mean and its Monte
Carlo SE per cell (`mean_borrowed_patients`); the summary takes it over no borrowing at the same drift, and a reference
against itself is exactly 0 with SE 0. For the commensurate model this includes its own flat logit prior, about 2
patients less than Beta(1, 1); `diag_borrowed_drift0_vs_own_end` gives the value over its no-external end. The commensurate value comes from 2,000 MCMC draws
per fit, so a single replicate carries a Monte Carlo error of about one or two patients; the cell mean over 500
replicates does not. The **half-borrowing drift** is, on each side, the smallest |drift| at which the borrowed patients
fall below half their drift-0 value, at the simulated drifts and linearly interpolated between them; empty, with the
reason, when fewer than 0.5 patients are borrowed at drift 0 or the value never halves inside the window.

A setting with any cell of a side missing is kept as incomplete for that window and never chosen; the command line
declares the grid's drifts by default, so a drift missing everywhere is caught. Everything is empirical: restricted to the
simulated settings and drifts, chosen and reported on the same replicates (so the screening gains are optimistic), and
the SE of a maximum is the pointwise SE where it occurs.

Outputs: `<grid>_joint_settings.csv` (one row per setting and window, the parameters as columns `p_<name>`),
`<grid>_joint_budgets.csv`, `<grid>_joint_budgets_wide.csv`, `<grid>_joint_frontier_points.csv`,
`<grid>_joint_frontier.csv` (the frontier list), `<grid>_joint_tolerable.csv`, `<grid>_joint_window_rules.csv`,
`<grid>_joint_header.json`, `heat_<grid>_<method>_<history>_<n_c>_w<W>_{type1,power,right_loss}.png`.

**SD-unit grids** (`--drift-scale sd`, and the rare-event family): one window of +-0.5 (`--window`); the worst type I error
over its 9 null drifts, the power at drift 0, the largest same-drift type I increase over no borrowing (both sides) and
the power gain over it at drift 0 (paired); budgets at +1 / +2.5 / +5 points of that increase, with the absolute worst
type I error beside it; the frontier on (worst type I error, power at drift 0); heat maps of both; the own-end diagnostic
in `diag_` columns (unpaired there: these bundles do not pair the own ends); the tolerable drift and window rules over the
window's drifts (a quarter and a half of the 0.4 SD effect); outputs as above without the window in the names and
without the wide budget table.

## Certification

`scripts/certify_calibration.py frontier-specs <grid>_joint_frontier.csv --out <job>/specs [--reps 2000] [--eval-reps 2000]
[--map-cache <map_cache.rds>]` treats a list from an SD-unit grid as the freeze (written before any certification
replicate) and builds the bundle with the existing `certification_bundle`: the certification seed stream, the null at
the 17 points of G (the window's drifts and midpoints) and the stress points -0.75 and +0.75 where the domain allows them
(only -0.75 at a control rate of 0.30); the evaluation stream, the effect at the 9 window drifts; 2,000 replicates per
point by default. no_borrow runs first in every scenario, and a listed method's own zero end that is another analysis
(commensurate_noext, ttp_a1) runs beside it and is paired in the evaluation. A listed robust MAP setting needs the
screening run's MAP cache, so its MAP prior is the screened one: the list must carry one screening MAP-prior digest for
its robust MAP settings, and before writing any spec the step recomputes that digest from the `--map-cache` file
(`engines/exec/map_priors.R` lists the file's priors exactly as `simulate.R` reports them for a run given the file, fit
seeds included) and refuses a file that differs, such as a refit of the same histories and settings with another seed,
which the engine's cache key does not tell apart. `frontier_freeze.json` records the list's checksum, the settings per
history and n_c, the experiment, the replicates, the MAP cache with its checksum and MAP-prior digest next to the
screening run's, and the code commit. The `report` step of `certify_calibration.py` reads the budget-based freeze
(`frozen.csv`); a report for the frontier bundle is not built yet.

Lists from the percentage-point scale are refused: their certification (the acceptance set of drifts in points, and its
stress points) is not built yet, and the SD-unit set would certify another window.

## Cost

Engine seconds per 1,000 fits from the pilot's cost ledger (`examples/oc_full/track_s_binary_pilot/cost_ledger.csv`,
one core; R start-up and data generation not included), measured on the 711db47 engines. Full pooling is priced at the
power prior's rate (the same analytic engine; the ledger has no full-pooling row).

On the engines from e48a535 on, NPP's quadrature takes about 40 ms per fit instead of 16 (exact decision probabilities),
so a future run should price NPP at about 73 seconds per 1,000 fits (the ledger's 49.1 plus 24): its 5,200,000 pilot
fits would take about 105 engine-hours instead of 71, the whole pilot about 360 instead of 326. `make_oc_grid.py` still
prices every method from the ledger, so its NPP estimates are low for runs on the new engines. The pilot itself ran on
711db47 at the old rate.

Pilot (`--joint --methods pilot`): 520 specs x 130 settings x 500 replicates = 33,800,000 fits, about 326 engine-hours,
plus 40 MAP priors (10 histories x 4 tau scales).

| Method | Settings | Fits | Seconds per 1,000 fits | Engine-hours |
|---|---|---|---|---|
| robust MAP | 29 | 7,540,000 | 49.4 | 103.6 |
| SAM | 30 | 7,800,000 | 39.8 | 86.1 |
| NPP | 20 | 5,200,000 | 49.1 | 70.9 |
| no borrowing (threshold family) | 23 | 5,980,000 | 15.5 | 25.8 |
| test-then-pool | 17 | 4,420,000 | 15.8 | 19.4 |
| power prior | 10 | 2,600,000 | 25.3 | 18.2 |
| full pooling | 1 | 260,000 | 25.3 | 1.8 |
| total | 130 | 33,800,000 | | 326 |

**Add-on** (`--joint --methods addon --engine-commit 711db472`): Steve's points that the pilot lacks, on exactly the
pilot's scenarios, seeds and replicates (the same 520 specs but for their configurations, so its results pair with the
pilot's replicate by replicate and its no_borrow cells must match the pilot's), for the pilot's engines: no_borrow, SAM
at prior odds 0.5 and 0.75 at each of the 5 deltas (10), the fixed power prior at a0 = 0.2, 0.3 and 0.5 (3, as a0 values,
ids `pp_a0_<a0>`), and robust MAP with a HalfNormal(0.01) tau prior at robust weights 0.2, 0.5 and 0.8 (3, ids
`rmap_t0.01_w<w>`; 0.5 is labelled `wow_mix50`). That last is the binary analogue of the WOW paper's Mix50 (the pooled
history with its full standard error, no between-study heterogeneity, robustified with weight 0.5): the 711db47 robust
MAP engine always fits gMAP and cannot take the pooled Beta, so tau = 0 is approximated by HalfNormal(0.01); its MAP
prior is close to the pooled history (homog3 history 1: informative ESS 303 of 300 patients). 17 settings, 520 x 17 x 500
= 4,420,000 fits, about 46 engine-hours (SAM 28.7, robust MAP 10.7, power prior 5.5, no borrowing 1.1), plus 10 MAP
priors (one per history). `bundle_meta.json` and every spec's design record the engine commit the bundle is for.

Other runs at 500 replicates: every method on the percentage-point grid, 520 specs x 222 settings = 57,720,000 fits,
about 717 engine-hours (the commensurate prior alone 231); the SD-unit grid, 200 specs x 222 = 22,200,000 fits, about 276;
the rare-event family, 240 specs x 222 = 26,640,000 fits, about 335 (its n_c = 100 priced at the ledger's n_c = 50
rates, since the ledger has no n_c = 100; the commensurate prior took 9% longer at 50 than at 20, so it may cost
somewhat more). `make_oc_grid.py --joint` writes the per-method table of any bundle (`cost_estimate.csv`).

Certifying the frontier lists of an SD-unit run at 2,000 replicates costs at most, with every method listing 8 settings
per history and n_c (plus full pooling, no_borrow and the two own zero ends): 20 history x n_c x 27 scenarios x 2,000 x
68 settings = 73,440,000 fits, about 1,010 engine-hours for the common-rate run, and 24 history x n_c x 28 scenarios =
91,392,000 fits, about 1,290, for the rare-event run. The real lists are shorter where a frontier has fewer than 8 points
at or below 0.10.

Run (a job folder J on the cluster; the commands of `docs/design/BENCHMARK_TRACK_S_BINARY.md` section 11 with the joint
bundle):

```
python scripts/make_oc_grid.py --joint --methods pilot --out $J/specs   # 520 specs, prefit_specs.jsonl, cost_estimate.csv, bundle_meta.json
Rscript engines/exec/prefit_map.R --specs $J/specs/prefit_specs.jsonl --out $J/map_cache.rds --report $J/map_priors.json
# array over $J/specs/specs.jsonl with MAP_CACHE=$J/map_cache.rds, then scripts/collect_oc.py <grid> --host local --remote $J
python benchmark/param_sensitivity/joint_summarize.py examples/oc_full/<grid>/oc_summary.csv [<add-on>/oc_summary.csv] --grid <grid> \
    --out <folder> --map-priors $J/map_priors.json [--engine-commit 711db472]   # --engine-commit for rows that do not record one
```
