# Joint tuning grids (binary endpoint): design

Every borrowing method's tuning parameters are explored jointly, not one at a time: for each method, history and current
control size, every combination on a declared grid is simulated, and the summary is the method's empirical frontier of
worst type I error against power, the power it buys within a type I budget, and how much it borrows and how fast it
backs off as the history drifts away. Frontier settings are then certified on fresh replicates. The one-parameter
ladders of `DESIGN.md` and `docs/design/BENCHMARK_TRACK_S_BINARY.md` are unchanged; the joint grids sit beside them.

Code: `src/dynborrow/sim/track_s_binary.py` (grids, scenarios, seeds), `scripts/make_oc_grid.py --joint` (screening
bundle and cost estimate), `engines/R/80_simulate.R` (borrowed patients), `joint_summarize.py` (summaries, heat maps,
certification list), `scripts/certify_calibration.py frontier-specs` (certification bundle).

## Scenarios (common-rate family, the default)

| | |
|---|---|
| histories | homog3 (3 x 100 at 0.30), hetero3 (3 x 100 at 0.25 / 0.30 / 0.35), single1 (1 x 300), homog5 (5 x 60 at 0.30), hetero5 (5 x 60 at 0.25 / 0.275 / 0.30 / 0.325 / 0.35); the five-study designs have the three-study designs' 300 patients and range of study rates, so they differ in the number of studies only. Realised histories from the history bank (K = 30 per design); the first k = 2 of each by default |
| control rate | population pooled rate 0.30 in every design |
| drift | on the risk scale in units of SD_REF = sqrt(0.30 x 0.70) = 0.458; the window -0.5 .. +0.5 SD in 9 steps of 1/8; positive = the history's rate is higher than the current control's; negative drift makes borrowing favour the treatment |
| anchor | the realised pooled rate of the history (conditional experiment, the default) or the population rate (repeated) |
| effect | 0.4 SD (risk difference 0.183) at drift 0 for power |
| current trial | n_c = 20 or 50 controls, 2 n_c treated; decision: posterior probability of a positive risk difference > 0.975 (test-then-pool: one-sided 0.025) |
| replicates | 500 per cell in screening |
| seeds | the screening stream with the calibration bundle's scenario ids and seeds: a setting that both sets hold gives identical results, and every setting of one history sees the same datasets |

### Rare-event family (`--family rare`)

| | |
|---|---|
| histories | single1r (1 x 600), homog3r (3 x 200), hetero3r (3 x 200 at p0 x 0.75 / 1 / 1.25), each at p0 = 0.05 and 0.10: six designs (`single1r_p05` .. `hetero3r_p10`), K = 30 histories each, every window and both stress points available |
| drift | on the log-odds scale: logit(p_c) = logit(anchor) - drift x ln 4. The drift coordinate keeps its points, so the window -0.5 .. +0.5 is an odds ratio of 2 .. 1/2 between the anchor and the current control (G and the stress points +-0.75 likewise) and every summary, selection and certification step reads it unchanged; the specs record the log-odds drift (`drift_log_odds`) |
| effect | the risk difference that gives 50% power without borrowing at n_c = 50 (n_t = 100) under the 0.975 rule, by the normal approximation for the one-sided unpooled Wald test: 0.0911 at p0 = 0.05 and 0.1158 at p0 = 0.10 (79% power at n_c = 100 by the same approximation); the same risk difference at every drift |
| units | sd_ref = sqrt(p0 (1 - p0)) (0.218 / 0.300) for the effect (effect_sd = RD / sd_ref: 0.418 / 0.386) and SAM's delta; v = p0 (1 - p0) for the commensurate prior; the power prior's a0 = patients / 600 |
| domain | every true rate strictly inside (0.005, 0.995): the common family's (0.02, 0.98) would refuse current-control rates of 0.013 that the family is for (an odds ratio of 1/2 from a realised rate of 0.025) |
| current trial | n_c = 50 or 100, 2 n_c treated |

The common-rate family's constants and functions are unchanged (its bundles are byte-identical); the family is a
property of each design. At these rates SAMprior clips its alternatives theta_h +- delta to [0.01, 0.99], so the lower
alternative is clipped for the larger deltas (from 0.2 SD at p0 = 0.05 for most histories, from 0.35 SD at p0 = 0.10),
and the weight's response to drift is asymmetric there. The robust MAP intercept prior (N(0, 2^2) on the logit scale)
carries more weight with rare events. The one-parameter ladders (`--calibration`) are set in the common family's units
and refuse the rare designs.

## Parameters and what each knob does

"How much at most" is what a setting borrows when the current control agrees with the history; "how fast it backs off" is
how quickly that falls as the drift grows. Some knobs act on both; the table names the main role first.

| Method | Grid | How much at most | How fast it backs off | Zero-borrowing end | Settings |
|---|---|---|---|---|---|
| Power prior | a0 = m / 300 with m = 0, 1, 2, 3, 5, 8, 12, 20, 30, 50 borrowed patients | m: exactly m patients' worth | never: a fixed a0 borrows the same at every drift | pp_m0 | 10 |
| NPP | a0 ~ Beta(m c, (1 - m) c); prior mean m = 0.02, 0.05, 0.1, 0.2, 0.5 x concentration c = 2, 10, 50, 250 | m, the prior mean of a0 (about m x 300 patients when c is large) | c: a small c lets the data move a0 (away from 0 when they agree, towards 0 when they conflict); a large c holds a0 near m, close to a fixed power prior | no borrowing (m -> 0) | 20 |
| Robust MAP | tau ~ HalfNormal(s) on the logit scale, s = 0.125, 0.25, 0.5, 1 x robust weight w = 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9 | w (the MAP part's prior weight is 1 - w), and s: a smaller s gives a narrower MAP prior holding more patients | the posterior weight moves to the vague Beta(1, 1) part as the data conflict: sooner with a larger w, and sooner with a smaller s (a narrower MAP prior accepts a narrower range of rates) | rmap_w1 | 29 |
| SAM | delta = 0.05, 0.1, 0.2, 0.35, 0.5 SD x prior odds of no conflict q = 0.01, 0.03, 0.1, 0.3, 1, 3; pooled Beta informative part | q: the weight is 1 / (1 + R / q), so q sets the weight at agreement | delta: the weight falls as the observed rate moves about delta / 2 from the historical rate; a small delta also lowers the weight at agreement, so delta is not a monotone borrowing knob | no borrowing (q -> 0) | 30 |
| Discount prior | alpha = alpha_max x F(p_hat), F the Weibull cdf; alpha_max = 0.1, 0.25, 0.5, 1 x scale = 0.05, 0.1, 0.135, 0.2, 0.35, 0.6 x shape = 1, 3, 10 | alpha_max: at most alpha_max x 300 patients | the scale is the agreement probability p_hat at which alpha is 63% of alpha_max (a smaller scale keeps borrowing until a stronger conflict); the shape is how sharply alpha drops there (1 gradual, 10 almost a step); with shape 1 and a large scale alpha stays below alpha_max even at agreement | discount_amax0 | 73 |
| Commensurate | tau ~ Gamma(g, g / (T v)), v = 0.21, prior mean T v = T current-control patients' worth of logit-scale precision; T = 0.3, 1, 3, 10, 30, 100 x g = 0.3, 1, 3 | T (up to the history's own 300) | g: a small g gives a diffuse prior on tau (mode 0 when g <= 1), so the data can cut the link when they conflict; a large g holds tau near its mean and backs off slowly | commensurate_noext: the same model without the external data, tau fixed at 1 | 19 |
| Test-then-pool | alpha_test = 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9 x test = chi-square, Fisher | fixed: all 300 historical controls when it pools | alpha_test: a larger alpha rejects equality more easily and stops pooling at smaller drifts; Fisher's exact test is more conservative than the chi-square test, so it pools up to larger drifts | ttp_a1: never pools (the test is not used, so alpha 1 is run once); the current-only Wald test | 17 |
| No borrowing | the 0.975 rule and the trial-only threshold family 0.99 .. 0.88 in steps of 0.005 | none | none | no_borrow | 23 |

221 settings per design. The 300 historical patients in the table are the common-rate designs'; the rare-event designs
have 600 (a0 = m / 600, at most alpha_max x 600, and so on). The robust MAP prior is fitted once per history and tau scale before the array runs
(`prefit_specs.jsonl` holds one spec per history with one setting per scale; `engines/exec/prefit_map.R`), and every
scenario of that history uses the same MAP prior. Every setting is checked against the method register's parameter schema
(`MethodRegister.validate_params`) when the bundle is written and in the tests.

Configuration ids name their values and are read back by `joint_parameters()`: `pp_m12`, `npp_m0.1_c50`,
`rmap_t0.25_w0.2`, `sam_d0.2sd_q0.3`, `discount_a0.5_s0.135_k3`, `commensurate_T10_g0.3`, `ttp_a0.2_fisher`, `nb_p0.95`,
and the zero ends above. `joint_config(id, design)` rebuilds a setting from its id (the power prior needs the design's
total historical size).

## Metrics (`joint_summarize.py`)

Per method x history x n_c, for every setting:

- **worst type I error**: the largest rejection rate with no effect over the 9 window drifts, and where; **power** at
  drift 0. Absolute values.
- **gains over the reference**: the largest same-drift type I increase over the window and the power gain at drift 0. The
  reference is no borrowing (paired differences and SEs from the simulator), or the method's own zero end when that is
  another analysis with its own error rates (commensurate_noext, ttp_a1; unpaired, SE from the independent-settings
  approximation). The other zero ends give the no-borrowing decisions exactly (pp_m0, rmap_w1, discount_amax0) or are the
  no-borrowing analysis itself (SAM and NPP, which reach it only in the limit, so no_borrow joins their settings as their
  zero end).
- **borrowed patients**: per replicate, `p (1 - p) / Var - 1 - (n_c + 2)`, with p and Var the posterior mean and variance
  of the current control rate. A Beta(a, b) posterior has `p (1 - p) / Var = a + b + 1`, and the no-borrowing posterior
  Beta(1 + x, 1 + n_c - x) has a + b = n_c + 2, so the value is 0 without borrowing, exactly a0 x the historical size for the power prior
  and the size of the Beta with the same mean and variance for mixtures and MCMC posteriors (negative when a conflict
  widens the posterior). Test-then-pool has no posterior; it is read through its Beta-equivalent prior updated with the
  current data, which gives all or none of the historical patients. The simulator reports the mean and its Monte Carlo SE per cell
  (`mean_borrowed_patients`); the summary takes it over the reference at the same drift (this removes the commensurate
  model's own offset: its no-external analysis has a flat logit prior, about 2 patients less than Beta(1, 1)), and a
  reference against itself is exactly 0 with SE 0. The
  commensurate value comes from 2,000 MCMC draws per fit, so a single replicate carries a Monte Carlo error of about one
  or two patients; the cell mean over 500 replicates does not.
- **half-borrowing drift**: on each side, the smallest |drift| at which the borrowed patients fall below half their
  drift-0 value, at the simulated drifts and linearly interpolated between them; empty, with the reason, when fewer than
  0.5 patients are borrowed at drift 0 or the value never halves inside the window.
- **frontier**: the settings no other complete setting dominates in (worst type I error, power at drift 0): none has a
  lower or equal worst type I error and a higher or equal power, one of them strictly.

Per method x history x n_c:

- **budget read-offs**: the largest power gain among all of the method's settings whose largest type I increase over the
  reference is at most +1, +2.5 or +5 percentage points, with the setting, the cost actually spent and where, and its
  absolute worst type I error.
- **heat maps** for the methods with two or more parameters: one PNG of the worst type I error and one of the power at
  drift 0 (%), rows = the knob for how much at most, columns = the knob for how fast it backs off, the discount prior
  faceted by its Weibull shape; the title gives the reference's value.
- **certification list**: up to 8 frontier settings with a worst type I error of at most 0.10 (`--frontier-max`,
  `--frontier-max-type1`), spread evenly in worst type I error from the lowest to the highest, both ends kept. With
  `--frontier-max 1` the list keeps, per method, history and n_c, the frontier setting with the highest power at drift
  0 under the type I limit (on a frontier, also the one with the highest worst type I error under it); a limit below 1
  is refused. Each row carries the MAP priors the screening run's robust MAP results held (`screen_map_priors_digest`,
  the digest `scripts/collect_oc.py` records, and `screen_map_cache`), empty when that history's results do not share one.

A setting with any cell of the window missing is kept as incomplete and never chosen; the command line declares the 9
window drifts by default, so a drift missing everywhere is caught. Everything is empirical: restricted
to the simulated settings and drifts, chosen and reported on the same replicates (so the screening gains are optimistic),
and the SE of a maximum is the pointwise SE where it occurs.

Outputs: `<grid>_joint_settings.csv` (one row per setting, with the parameters as columns `p_<name>`),
`<grid>_joint_budgets.csv`, `<grid>_joint_frontier.csv` (the certification list), `heat_<grid>_<method>_<history>_<n_c>_{type1,power}.png`.

## Certification

`scripts/certify_calibration.py frontier-specs <grid>_joint_frontier.csv --out <job>/specs [--reps 2000] [--eval-reps 2000]
[--map-cache <map_cache.rds>]` treats the list as the freeze (written before any certification replicate) and builds the
bundle with the existing `certification_bundle`: the certification seed stream, the null at the 17 points of G (the
window's drifts and midpoints) and the stress points -0.75 and +0.75 where the domain allows them (only -0.75 at a
control rate of 0.30); the evaluation stream, the effect
at the 9 window drifts; 2,000 replicates per point by default. no_borrow runs first in every scenario, and a listed
method's own zero end that is another analysis (commensurate_noext, ttp_a1) runs beside it and is paired in the
evaluation. A listed robust MAP setting needs the screening run's MAP cache, so its MAP prior is the screened one: the
list must carry one screening MAP-prior digest for its robust MAP settings, and before writing any spec the step
recomputes that digest from the `--map-cache` file (`engines/exec/map_priors.R` lists the file's priors exactly as
`simulate.R` reports them for a run given the file, fit seeds included) and refuses a file that differs, such as a
refit of the same histories and settings with another seed, which the engine's cache key does not tell apart.
`frontier_freeze.json` records the list's checksum, the settings per history and n_c, the experiment, the replicates,
the MAP cache with its checksum and MAP-prior digest next to the screening run's, and the code commit. The `report` step of `certify_calibration.py` reads the budget-based
freeze (`frozen.csv`); a report for the frontier bundle is not built yet.

## Cost

Engine seconds per 1,000 fits from the pilot's cost ledger (`examples/oc_full/track_s_binary_pilot/cost_ledger.csv`,
one core; R start-up and data generation not included). Default screening run: 5 designs x 2 histories x 2 n_c x 10
scenarios (9 null drifts and the power at drift 0) = 200 specs x 221 settings x 500 replicates = 22,100,000 fits.

| Method | Settings | Fits | Seconds per 1,000 fits | Engine-hours |
|---|---|---|---|---|
| commensurate | 19 | 1,900,000 | 168.4 | 88.9 |
| discount prior | 73 | 7,300,000 | 30.4 | 61.6 |
| robust MAP | 29 | 2,900,000 | 49.4 | 39.8 |
| SAM | 30 | 3,000,000 | 39.8 | 33.1 |
| NPP | 20 | 2,000,000 | 49.1 | 27.2 |
| no borrowing (threshold family) | 23 | 2,300,000 | 15.5 | 9.9 |
| test-then-pool | 17 | 1,700,000 | 15.8 | 7.5 |
| power prior | 10 | 1,000,000 | 25.3 | 7.0 |
| total | 221 | 22,100,000 | | 275 |

Plus the MAP prefit: 40 MAP priors (10 histories x 4 tau scales), seconds each. `make_oc_grid.py --joint` writes this
table for any bundle (`cost_estimate.csv`).

Rare-event family (`--joint --family rare`): 6 designs x 2 histories x 2 n_c x 10 scenarios = 240 specs x 221 settings x
500 replicates = 26,520,000 fits, about 334 engine-hours (commensurate 111, discount prior 73, robust MAP 48, SAM 40, NPP
33, no borrowing 12, test-then-pool 9, power prior 8), plus 48 MAP priors. The ledger has no n_c = 100, so those fits are
priced at its n_c = 50 rates (the commensurate prior took 9% longer at 50 than at 20, so n_c = 100 may cost somewhat
more).

Certifying the frontier lists at 2,000 replicates costs at most, with every method listing 8 settings per history and n_c
(plus no_borrow and the two own zero ends): for the common-rate run, 20 history x n_c x 27 scenarios x 2,000 x 67
settings = 72,360,000 fits, about 1,000 engine-hours (a listed commensurate setting alone is about 50 of them); for the
rare-event run, 24 history x n_c x 28 scenarios (both stress points exist there) = 90,048,000 fits, about 1,280. The real
lists are shorter where a frontier has fewer than 8 points at or below 0.10.

Run (a job folder J on the cluster; the commands of `docs/design/BENCHMARK_TRACK_S_BINARY.md` section 11 with the joint
bundle):

```
python scripts/make_oc_grid.py --joint --out $J/specs                      # 200 specs, prefit_specs.jsonl, cost_estimate.csv
                                                                          # (--family rare: 240 specs)
Rscript engines/exec/prefit_map.R --specs $J/specs/prefit_specs.jsonl --out $J/map_cache.rds --report $J/map_priors.json
# array over $J/specs/specs.jsonl with MAP_CACHE=$J/map_cache.rds, then scripts/collect_oc.py <grid> --host local --remote $J
python benchmark/param_sensitivity/joint_summarize.py examples/oc_full/<grid>/oc_summary.csv --grid <grid> --out <folder>
python scripts/certify_calibration.py frontier-specs <folder>/<grid>_joint_frontier.csv --out $C/specs --map-cache $J/map_cache.rds
```
