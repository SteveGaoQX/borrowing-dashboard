# Operating characteristics, continuous endpoint, fixed history (2026-10-27)

Steve (2026-10-27): "先固定历史好一点，如果要 compare across method". To compare methods, the historical studies are kept
**fixed** (one realised history per scenario, as in a real design question) and only the current trial is simulated.
This note is the design, the scenario table with the reason for each dimension, how to run it, and the record of the
checks (three self-checks, three rounds with Codex). Results: `examples/oc_full/continuous_v1/` and
`docs/EVALUATION.md` §2 (continuous).

## 1. What "fixed history" means for the numbers

Every operating characteristic here is **conditional on the realised history**: the drift axis measures the true
current-control mean against the observed (fixed) historical mean, so the historical sampling error is part of the
drift, not of the replicate-to-replicate variation. Two consequences, both visible in the results:

- At drift 0 the history matches the truth exactly, so full pooling is slightly *conservative* there (with known SDs,
  n_c = 20 and 300 historical patients: type I error 0.019, not 0.025; Codex round 1 computed the closed form). With a
  redrawn history (the binary grid_v1) drift 0 means "same truth", and pooling holds 0.025 on average over histories.
- The MAP prior of RMAP depends only on the history, so it is fitted once per history (section 3) and is the same
  object in every replicate and scenario, as in a real design.

## 2. Simulator (`engines/R/80_simulate.R`, CLI `engines/exec/simulate.R`)

- **Both endpoints, both history modes.** `spec.endpoint` absent = binary (old specs run unchanged);
  `spec.history_mode` = `fixed` | `redraw`, absent = `redraw` (grid_v1). Fixed: `historical` holds the observed data
  (binary `{n, x}`, continuous `{n, mean, sd}`); redraw: generating parameters (`{n, p}`, or the true study mean and SD).
  `scripts/make_oc_grid.py` (binary) now writes `fixed` by default with x = round(n p) (`--history-mode redraw`
  reproduces grid_v1); the continuous generator writes `fixed`.
- **Continuous data, exactly through the sufficient statistics**: arm mean = mu + sigma / sqrt(n) Z, arm sd =
  sigma sqrt(qchisq(U, n - 1) / (n - 1)), Z and U independent. The engines then plug the arm sd in as the known SD
  (`docs/design/CONTINUOUS_ENDPOINT.md`), so the OC include that approximation. `current_sd = "true"` is the
  **known-SD benchmark**: the same Z, arm sd = sigma.
- **Common random numbers.** Replicate i draws its data with seed (seed x 1000 + i); one seed (2027) for the whole
  continuous grid; the current trial is drawn first in a fixed order (Z_t, Z_c, U_t, U_c; chi-square by inversion, so
  each draw uses a fixed number of uniforms). Every scenario therefore sees the same standardised deviates, whatever its
  sizes, history or truth. Every configuration starts from the random-number state right after the data were drawn and
  gets the same engine seed (replicate seed + `engine_seed_offset`, 10^6 in the continuous grid, so the posterior draws
  do not reuse the data's random numbers; offset 0 = the original simulator's convention, kept for old specs).
- **The analysis code path.** Each replicate x configuration goes through `run_configuration()`, the dispatcher of an
  observed-data analysis (dataset validation, the continuous-method guard, the engines, the common-currency comparison
  block). A method added to the dispatcher, e.g. the continuous TEST_THEN_POOL / DISCOUNT_PRIOR / NPP / COMMENSURATE
  being added in a parallel session, can be simulated without touching the simulator: add it to the grid's
  configurations. The old `engine_for` map is gone.
- **Binary regression.** The HEAD simulator with the HEAD engines and the new simulator give identical results on two
  grid_v1 specs (all nine configurations, every original output field; the new fields are additive), with one
  exception that is a fix: COMMENSURATE's `weight_definition`, which the old simulator lost (its extra metadata-only
  fit had no seed and failed, so grid_v1's CSV has it empty in all 40 rows). The original draw order (historical counts,
  then treatment, then control) and the seed arithmetic are kept, and the new collector re-collects grid_v1's CSV byte
  for byte. Archived grid_v1 numbers are not a bitwise baseline: the binary RMAP engine changed after that run
  (RMAP 1.1, 2026-10-25).
- **Posterior draws.** The continuous engines summarise the mean difference from posterior draws; the grid uses 20,000
  (the analysis default in `plans.py`), so the posterior probability near the 0.975 threshold has a Monte Carlo SE of
  about 0.001 per replicate.

## 3. MAP prior: fitted once per history, checked, frozen

`fit_map_mixture()` / `fit_map_mixture_normal()` memoise the fit per (endpoint, study-level history, MAP settings: tau
prior, intercept prior, number of components, MCMC settings) when `options(borrowengines.map_cache)` holds an
environment; analyses never set it. `engines/exec/prefit_map.R` runs every configuration of the spec bundle once on its
fixed history with a dedicated seed (101), saves the cache, and reports for each prior: R-hat, the fitted mixture against
the MCMC predictive draws it approximates (quantiles 2.5 / 25 / 50 / 75 / 97.5%, gap in MAP-SD units), mean, SD and
ELIR ESS, and the same summaries refitted with a second seed (202). The array tasks load the cache **frozen**
(`--map-cache`): a history or setting it does not hold is an error, never a silent refit. Six priors in this grid (three
histories x two tau priors; the robust weight is applied after the fit, so two robust weights share one prior). The
report is `examples/oc_full/continuous_v1/map_priors.json`.

## 4. Metrics (per scenario x configuration), each with its Monte Carlo SE

| metric | definition | MC SE |
|---|---|---|
| rejection rate | P(posterior probability of benefit > 0.975): type I error at effect 0, power otherwise | sqrt(p(1 - p) / R) |
| bias, RMSE | of the posterior mean of the mean difference (MD = treatment - control; raw `bias` in outcome units); also in SDs of the current control (`*_sd`), where only `bias_sd` is signed so that positive favours the treatment | sd / sqrt(R); RMSE: sd(squared error) / (2 RMSE sqrt(R)) |
| coverage, width | of the 95% equal-tailed interval of the MD | sqrt(c(1 - c) / R); sd / sqrt(R) |
| borrowing weight | each method's own weight (a0; RMAP prespecified 1 - w; SAM data-dependent w); definitions differ, never compared across methods | sd / sqrt(R) |
| posterior informative weight | RMAP / SAM: weight of the informative components in the control posterior | sd / sqrt(R) |
| prior ESS | ELIR ESS of the effective control prior (comparison block), re-expressed in patients with the true SD (the platform's unit, the observed current-control sd, varies between replicates); for SAM this is the information of its data-dependent effective prior | sd / sqrt(R) |
| borrowed fraction | the comparison block's position on the no-borrowing (0) to full-pooling (1) ESS scale | sd / sqrt(R) |
| posterior precision gain | sigma^2 (1 / Var_post - 1 / Var_no-borrowing) of the control mean, in current-control patients with the true SD; total mixture variance; negative when a conflict widens the posterior. A precision measure, not a count of patients actually borrowed: a biased posterior can score high, so read it next to bias and coverage. For a fixed power prior it equals sigma^2 a0 sum_h n_h / s_h^2 exactly: a0 x 300 for the synthetic histories, a0 x 671 for Crohn (a test checks the identity) | sd / sqrt(R) |
| paired differences | rejection and squared-error differences against the NO_BORROW configuration on the same replicates | sd(difference) / sqrt(R) |
| failures | attempted, failed, failure rate with its MC SE and a one-sided 95% upper bound (0 of 2,000 -> 0.0015); replicates with engine warnings and the first warning | — |

The maxima reported in `docs/EVALUATION.md` are maxima over the evaluated drift points, not guaranteed worst cases.
Power is compared at the common 0.975 threshold, next to the type I error at the same drift; no threshold is
calibrated, so no "best method" claim follows from power alone.

## 5. Scenario table

Every scenario runs the same 14 configurations on the same replicate datasets, 2,000 replicates (the first run had the
first 10; the four stage-3 methods followed the same evening with the same seeds, see section 8).

| dimension | values | why |
|---|---|---|
| fixed history | `homog3`: 3 studies x n = 100, sd = sigma = 10, means 49 / 50 / 51; `hetero3`: means 47 / 50 / 53; `crohn`: the RBesT Crohn placebo arms (`examples/datasets/rbest_crohn.json`, 6 studies, N = 671, sd 88, lower is better) | homog3 vs hetero3 is a controlled heterogeneity contrast: the same pooled mean (50) and total information, spread equal to sampling noise (Cochran's Q = 2 on 2 df, I^2 = 0) vs Q = 18 (I^2 = 0.89, DerSimonian-Laird tau = 0.28 sigma). Only methods that model between-study heterogeneity (RMAP) can react; FULL_POOL, PP_FIXED and SAM with the pooled prior are identical between the two, which the tests use as a check of the common random numbers. Crohn is a real case study (Q = 11.3 on 5 df, I^2 = 0.56), not a third heterogeneity level: study count, sizes and total information all change. sigma = 10 checks that nothing assumes sigma = 1. |
| drift | the pooled historical mean is better than the true current-control mean by s SDs, s in {-1, -0.75, -0.5, -0.375, -0.25, -0.125, 0, +0.125, ..., +1}; "better" follows `endpoint.direction`, so s < 0 (history worse) always favours the treatment | both directions and 0; steps of 1/8 SD up to 0.5 SD, where the methods differ most: SAM's prior weight crosses 1/2 where the observed gap is delta / 2 = 0.125 or 0.25 SD, and full pooling's type I error climbs from 0.08 to 0.8 between 0.1 and 0.5 SD at n_c = 20 |
| drift anchor | the precision-weighted pooled historical mean (50; -44.77 for Crohn) | method-free and what FULL_POOL centres on; one anchor for every method. The MAP priors centre slightly elsewhere: 49.98 to 50.04 for the synthetic histories (offset under 0.01 SD), -49.14 (tau ~ HN(sigma / 8)) and -50.05 (HN(sigma / 2)) for Crohn, i.e. 0.05 and 0.06 SD *better* than the pooled mean (lower is better), so at pooled drift 0 the Crohn MAP prior sits slightly on the side that favours the control (`map_priors.json` has the means) |
| current-control size | n_c in {20, 50}, n_t = 2 n_c | 20 = the Crohn trial (20 placebo, 39 active); current-control SE 0.224 / 0.141 SD; the history holds 15x / 6x (synthetic) or 34x / 13x (Crohn) the current control |
| treatment effect | 0 (type I error) and 0.4 SD in the benefit direction (power) | with known SDs and fixed history, power is 0.31 / 0.64 without borrowing and 0.67 / 0.96 with full pooling at drift 0 (n_c = 20 / 50): borrowing's gain is visible at both sizes; full pooling saturates at n_c = 50 |
| arm SD in the analysis | plug-in (main grid, as in practice); known SD for homog3 (52 more scenarios) | separates the plug-in approximation from borrowing: with the plug-in SD, no borrowing's type I error is about 0.029 (n_c = 20) and 0.026 (n_c = 50) instead of 0.025 |

208 scenarios = 3 histories x 13 drifts x 2 n_c x 2 effects (156) + the known-SD block (52); 14 configurations;
2,000 replicates per cell: Monte Carlo SE 0.0035 at a 2.5% type I error, 0.011 at power 0.5, 0.005 at 95% coverage.

**Configurations** (settings with units in outcome units):

| config | method | settings | reason |
|---|---|---|---|
| no_borrow | NO_BORROW | control prior N(0, (100 sigma)^2) | anchor |
| full_pool | FULL_POOL | a0 = 1 | anchor |
| pp_a0_0.25, pp_a0_0.5 | PP_FIXED | a0 = 0.25, 0.5 | static discounting: 75 / 150 of the 300 synthetic historical patients |
| rmap_w0.2, rmap_w0.5 | RMAP | robust weight 0.2 / 0.5; tau ~ HalfNormal(sigma / 2) | the platform's RMAP default: tau prior as in the RBesT normal-endpoint article; intercept N(0, (100 sigma)^2) and robust component N(MAP mean, sigma^2) (the article uses N(0, sigma^2) and robust mean -50) |
| rmap_w0.2_tau8, rmap_w0.5_tau8 | RMAP | the same with tau ~ HalfNormal(sigma / 8) | labelled sensitivity: with three studies the tau prior decides how much RMAP borrows (for homog3 under HN(sigma / 2) the MAP prior holds 46 of 300 patients, the robustified prior with w = 0.2 33); crossed with both robust weights |
| sam_d0.25sd, sam_d0.5sd | SAM | delta = 0.25 / 0.5 sigma (2.5 / 5; 22 / 44 for Crohn), pooled normal informative prior, LRT weight | the margin decides where SAM stops borrowing; 0.5 sigma is the dashboard default. At observed agreement the SAM weight is 0.65 / 0.92 (n_c = 20) and 0.83 / 1.00 (n_c = 50) |
| ttp_a0.05 | TEST_THEN_POOL | two-sided z-test of the current-control mean against the pooled historical mean at alpha 0.05; pool if not rejected | register default, as in the binary grid; frequentist: one-sided Wald decision, no posterior |
| discount_weibull | DISCOUNT_PRIOR | Weibull discount function (shape 3, scale 0.135), alpha_max 1, exact p_hat | register default, as in the binary grid |
| npp | NPP | a0 ~ Beta(1, 1), known-variance normalized power prior (quadrature over a0) | register default, as in the binary grid |
| commensurate | COMMENSURATE | tau ~ Gamma(0.001, 0.001 sigma_ref^2) (the binary default made unit-free; its confirmation is open with Steve), quadrature over tau | register default, as in the binary grid |

Fallback components are not the no-borrowing prior: RMAP's robust component and SAM's non-informative component are
unit-information normals centred on the history (one historical-equivalent patient), so an adaptive method that stops
borrowing is close to, not equal to, no borrowing.

## 6. How to run

```bash
python scripts/make_oc_grid_continuous.py --out /scratch4/yxu70/$USER/borrowing-oc/continuous_v1/specs   # 208 specs, one bundle
sbatch --wrap "source rockfish/env.sh; cd engines; Rscript exec/prefit_map.R --specs <job>/specs/specs.jsonl --out <job>/map_cache.rds --report <job>/map_priors.json"
sbatch --array=1-52%52 --export=ALL,SPECS=<job>/specs/specs.jsonl,OUT_DIR=<job>,PER_TASK=4,MAP_CACHE=<job>/map_cache.rds,REPS_OUT=1 rockfish/oc_bundle.slurm
# configurations added later (the stage-3 methods, 2026-10-27): the same scenarios and seeds, only the new configurations
# plus no_borrow (the paired reference), merged into the archive; the merge refuses a configuration that differs between runs
python scripts/make_oc_grid_continuous.py --out <job2>/specs --configs no_borrow,ttp_a0.05,discount_weibull,npp,commensurate
sbatch --array=1-26%26 --export=ALL,SPECS=<job2>/specs/specs.jsonl,OUT_DIR=<job2>,PER_TASK=8 rockfish/oc_bundle.slurm
python scripts/collect_oc.py continuous_v1 --host local --remote <job2> --add
python scripts/collect_oc.py continuous_v1 --host local --remote <job>   # on Rockfish (from the laptop: --host rockfish);
                                                                      # examples/oc_full/continuous_v1: CSV, archive, map_priors.json, figures
```

`rockfish/oc_bundle.slurm` runs four scenarios per array task and writes one tarball per task: the yxu70 group's
/scratch4 quota counts files and was full on 2026-10-27. The run of 2026-10-27 (array 32611761, 52 tasks, 0 failures)
left its job folder at `/scratch4/yxu70/qgao13/borrowing-oc/continuous_v1/`: the spec bundle, the MAP cache, and one
`tasks.tar` with the 52 task tarballs (per-scenario JSON and per-replicate numbers; untar it in place to re-collect). /scratch4 is purged about every
three months; everything in it is reproducible from the generator, the code and the seed.

## 7a. Results in brief

`docs/EVALUATION.md` §2 has the tables and readings. In one paragraph: static borrowing (full pooling, a0 = 0.25 / 0.5)
gains the most power under agreement and its type I error climbs to 0.15-0.32 at a 0.25-SD drift and 0.54-0.86 at 0.5 SD
(n_c = 20) when the history is worse than the current control; robust MAP and SAM bound the inflation (largest type I
error over the evaluated drifts 0.045-0.16 and 0.10-0.23) and pay for it in power under agreement; SAM's peak sits at a
moderate drift and grows with n_c, robust MAP's sits further out and shrinks with n_c; test-then-pool, the discount
prior and the normalized power prior keep most of full pooling's power under agreement but let the most through at
moderate drift (largest type I error 0.23-0.42), and the commensurate prior behaves like robust MAP; history
heterogeneity changes only robust MAP; at drift 0 every number is conditional on a history that happens to equal the truth, so static borrowing is
conservative there.

## 7. Not covered here

PSCL (participant-level; checklist row B2 keeps the continuous PSCL OC study as a to-do); unequal historical and current
SDs; a single-study history; type-I-error-calibrated power; exact (draw-free) continuous
posterior summaries in the shared helper.

## 8. Review record: three self-checks, three rounds with Codex

Codex = GPT-6 astra through the Codex CLI (`codex exec -s read-only -c model_reasoning_effort="high"`), run from a
throwaway clone so it could read the code. Each round stated the purpose, the metrics checked, the cases tested and why.

**Self-check 1 (design, before code).** The drift and effect sign algebra for both endpoint directions (now a test);
closed-form expectations for the anchors; the cost per replicate measured on Rockfish (without a cache RMAP refits its
MAP prior in 1.6-3.5 s per call, so a fixed history must fit it once); the RMAP prior ESS under HN(sigma / 2) with three
studies (the robustified prior with w = 0.2 holds 33 of 300 patients), which led to the tau-prior sensitivity configurations.

**Codex round 1 (design, before any code; 19 findings).** Adopted:
- the plug-in SD is not a known-variance analysis (no borrowing: type I error 0.0286 / 0.0264 at n_c = 20 / 50 by
  numerical integration) → the known-SD benchmark block;
- fixed history needs its own benchmarks (full pooling at agreement: type I error 0.019 / 0.015, power 0.67 / 0.96, not
  the redraw numbers I had planned with) → "conditional on the history" wording, corrected numbers, closed-form checks;
- separate random-number streams → engine seed offset for new grids; every configuration starts from the post-data RNG
  state (this also makes the binary regression exact);
- the MAP prior: valid to fit once, but freeze and check it → `prefit_map.R` with a dedicated seed, convergence,
  mixture-vs-MCMC quantiles and a second-seed refit, a frozen cache (a missing prior is an error); cache keyed on endpoint,
  full study data and MAP settings, emptied per replicate in redraw mode, option restored;
- "posterior borrowed patients" overstated → renamed "posterior precision gain", total mixture variance, the power-prior
  identity as a test; ESS also in true-SD units, because the platform's unit (the observed sd) varies between replicates;
- failures: rate, MC SE, a one-sided upper bound, warnings; paired MC SEs for differences against no borrowing;
- power compared at the common threshold only next to the type I error at the same drift; maxima are "over the
  evaluated drifts";
- RMAP: the tau prior crossed with both robust weights (2 x 2), HalfNormal(sigma / 8) labelled as sensitivity;
- drift steps of 1/8 SD, which cover SAM's transitions at delta / 2; fallback components described; the "article
  setting" wording corrected (the article's intercept prior is N(0, sigma^2) and its robust mean -50); "without
  saturating" removed (full pooling reaches 0.96 at n_c = 50);
- the binary regression is against the current simulator and engines, not against the archived grid_v1 numbers (the
  binary RMAP engine changed on 2026-10-25).

Not adopted, with the reason:
- exact (draw-free) continuous posterior summaries in the shared helper `assemble_from_control_normal_mixture`: correct
  and cheap, but it changes every continuous analysis result and a parallel session is extending that helper today. The
  grid uses 20,000 draws (the analysis default), so the posterior probability near 0.975 has a Monte Carlo SE of about
  0.001 per replicate; noted as a follow-up;
- type-I-error-calibrated power: not requested, and doing it properly needs an independent calibration run; the
  per-replicate numbers are kept in the job folder for it;
- effect 0.3 SD instead of 0.4 SD: no borrowing would have power 0.19 at n_c = 20, too low to show differences;
- more replicates at the null scenarios: 2,000 give MC SE 0.0035 at 2.5%, enough for the comparisons made here.

**Codex round 2 (implementation, while the grid ran; 9 findings, none high; the grid's numerical path found correct).**
Adopted: the paired reference is the NO_BORROW configuration wherever it sits (was: the first one); metric-specific
denominators when a probability or an interval is undefined; warnings of failed fits counted; the CSV keeps every MC SE
and diagnostic (failure rate, warnings, metric counts, reference); the collector tolerates missing summaries, checks the
collected scenarios against the spec bundle and stops on a gap, and task tarballs are published atomically; the KPI
tiles handle partial data; two sentences of this note corrected (the power-prior identity is a0 x 671 for Crohn; the
MAP offsets are given above, not computed in `map_priors.json`). The R fixes were applied after the grid ran; they
cannot change its numbers (NO_BORROW is the first configuration of every spec and every metric was defined in every
replicate), and two scenarios re-run with the fixed code give identical results (section 8, self-check 3).
Not adopted: keeping the per-replicate files in the repository archive (about 250 MB); they stay in the job folder's
`tasks.tar` and are reproducible bit for bit from the specs, the code and the seed.

**Self-check 2 (implementation).** `engines/tests/testthat/test-simulate.R` (75 assertions) and
`tests/test_oc_continuous.py`; the binary regression above; the new collector re-collects grid_v1's CSV byte for byte; a
30-replicate smoke of five continuous scenarios with the prefit cache; the diff read line by line. Found and fixed here:
the bias was computed as mean(est - truth), which differs from the original mean(est) - truth in the last bit; a redrawn
history reported the last replicate's MAP prior; the prefit script still read one file per spec after the specs became a
bundle; macOS tar metadata files (`._*.R`) that the engine loader would have sourced, removed before any run.

**Self-check 3 (results).** The known-SD block against closed forms for no borrowing, full pooling and both power priors
(rejection, coverage, bias, RMSE, width; 208 cells: none beyond 3 SEs, about 5% beyond 2, as chance predicts; for the
rates the binomial SE at the closed-form probability, since the estimated SE is near 0 for rare events; the
draw-based interval is about 0.03% narrower than the exact one, visible only because its MC SE is tiny); the precision
gain equals a0 x N_h to 1e-14; no borrowing's plug-in type I error against a numerical integral (0.0286 / 0.0264; the
Crohn n_c = 50 value 0.0185 is the other tail of the same replicates: replicate by replicate it agrees with the plug-in
z-test, 0.0170, except 3 replicates at |z| = 1.95); the non-RMAP configurations identical between the two synthetic
histories; two scenarios re-run with the final code identical field by field; the MAP prefit report (R-hat <= 1.003; the
second-seed refit: means within 0.13 outcome units, SDs and ESS within 7%; the fitted mixture within 0.18 MAP-SD of the MCMC quantiles, the largest
gap at the 97.5% tail of the Crohn HN(sigma / 2) prior); 0 failures and 0 warnings in 4,160,000 fits; the Simulations page
checked in the browser at 1440 x 900 (labels shortened to fit, the selected-cell table put in drift order).

**Codex round 3 (results and presentation; 9 findings, none high; it re-derived the 120 numbers of the two report
tables, the 208 specs and the 2,080 CSV rows and found no engine bug).** Adopted: the MC SE scale stated with the report
tables, maxima described as pointwise rates, MC SEs in the page's hover text and table tooltips, error bars on the
known-SD figure; "robust MAP lies in between" corrected (on the Crohn history it is below both anchors at drift 0); the
cost of borrowing when the history is better than the current control, negative precision gains and an estimation table
(bias, RMSE, width) added to the readings; the page states the decision rule, MD = treatment - control and the benefit
direction of the effect, calls the prior-ESS borrowed fraction by that name, offers the prior ESS, and explains precision
gain and RMAP's w; the SE convention of the closed-form check stated; stale numbers here corrected (MAP prior ESS 46 vs
33 for the robustified prior; second-seed means within 0.13; R-hat <= 1.003); the precision-gain figure's labels
shortened; the collector prints where each maximum occurs. Not adopted: an MC SE printed next to every number of the
report tables, which would double their width; each table states its SE scale instead, and the CSV has every SE.

**Follow-up run: the four stage-3 methods (2026-10-27 evening).** Continuous TEST_THEN_POOL and DISCOUNT_PRIOR (stage 3a)
and NPP and COMMENSURATE (stage 3b) reached main after the first run. They ran on the same 208 scenarios with the same
seed and engine-seed offset (array 32614483, 26 tasks x 8 scenarios, about 3 min per scenario), together with no_borrow
as the paired reference, and `collect_oc.py --add` merged them into the archive: a configuration's results depend only on
the replicate's data and seeds, so the merge equals one run of all 14. Checks: the merge compares the configuration both
runs share (no_borrow) field by field and refuses any difference (it passed for all 208 scenarios); all 12 non-RMAP
configurations, the four new ones included, are identical between the two synthetic histories, as the algebra predicts
(their normalising constants and marginal likelihoods drop the between-study dispersion); 0 failures in 1,664,000 more
fits. The 416,000 engine warnings are test-then-pool's note on every replicate that its decisions are frequentist
one-sided Wald tests; nothing else warned.
