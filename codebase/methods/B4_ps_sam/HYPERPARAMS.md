# B4 PS-SAM — hyperparameters

## For the comparison page

Sources: Zhao et al. (2025), J Biopharm Stat 35(6):1067–1082 (PS-SAM); Yang et al. (2023), Biometrics 79(4):2857–2868
(SAM; PMC10842647); runs/7 (PR 24).

- **δ: (a) and (b).** SAM: set "through consultation with domain experts and regulatory bodies" (Sec. 2.2), then the
  prior is "essentially calibration-free" (Sec. 2.2.2). Not fixed: binary 0.1, normal 0.2σ, 0.5σ, 0.8σ (SAM Sec. 3.1);
  PS-SAM binary 0.15, normal 1 with σ 3.5 (≈ 0.29σ) (p. 1073), calibrating the cutoff C instead. Larger δ keeps more
  weight on the informative component, so power and type I error both rise. Range: binary {0.05, 0.1, 0.15, 0.2};
  continuous {0.1, 0.2, 0.3, 0.5} × the current-control SD.
- **prior_odds: (a) and (b).** SAM defines the PPR weight with prior odds (Eq. 4) but uses the LRT everywhere
  (Sec. 3.1); PS-SAM uses only w = R/(1 + R) (p. 1070). For continuous, odds k and the vague width are one knob
  (k 0.003 with N(0, 711²) ≈ k 0.3 with unit information, runs/7). Fix: continuous 0.3, binary unset.
- **nf_prior: (b).** SAM: uniform or Jeffreys for binary, unit information otherwise (Sec. 2.1); PS-SAM Beta(1, 1)
  (pp. 1070–1071). Fix those (runs/7 moved continuous to unit information).
- **trim: modelling choice.** PS-SAM: a symmetric rule "can be used", "e.g." [0.1, 0.9] (p. 1071), not varied. With far
  more external than current controls [0.1, 0.9] drops 45–87 % of them and leaves a bias of −0.216 under imbalance
  ([0.01, 0.99]: +0.001; `examples/oc_demo_ps_sam`); runs/7 chose [0.01, 0.99]. Fix [0.01, 0.99].
- **PS model, weighting: platform-fixed, as PS-SAM_W.** Logistic PS (p. 1071), weights rescaled to Kish n*, though
  "other choices for n*_h may be used" (p. 1071). PS-SAM_M (nearest neighbour, caliper 0.2 SD of logit PS, 1:2;
  p. 1070) is not on the platform.
- Binary informative component: Beta(1 + S, 1 + n* − S) as SAM Sec. 2.2 and PS-SAM; SAMprior leaves out the 1s
  (runs/7).

**Conclusion:** tune δ only; fix prior odds (continuous 0.3, binary LRT), unit-information / Beta(1, 1) vague
component, trim [0.01, 0.99]. δ and the odds move borrowing the same way, so not both.

## Earlier notes (platform defaults of 2026-10-27, reference)

**Platform defaults decided 2026-10-27.** Steve: "PS score 我们自己 rockfish 上弄过，先默认用那个，然后把这个 setup 需要记录一下"
(use the propensity-score setup we ran on Rockfish as the default, and record it). The register entry `PS_SAM` 1.0
(`src/dynborrow/register/methods.yaml`, engine `engines/R/24_engine_ps_sam.R`) therefore takes its defaults from the PS-SAM
block that Steve and Lang Lang ran in the RWD_lang study. Section 1 lists every default with its source, SAMprior's own
default where it differs, and why the platform uses its value; section 2 is the check that the platform reproduces that
block; section 3 is the package reference (round-1 draft, 2026-10-19, updated). The reasons in one page:
`docs/design/PS_SAM.md`.

Sources. RWD_lang = `rockfish:~/research_project/RWD_lang`, commit 98dd9b79 (2025-06-12): the PS-SAM block of
`R/experiment/26/parallel_comparison.R` lines 119-152 (exp 27: the same block at lines 133-166, only the decision counter
differs), copied in `codebase/own_projects/RWD_lang/R/experiment/`; the data generator
`R/func/experiment_sim_data/26/sim_data_func.R` (on Rockfish only). It ran 1000 seeds x 4 cells in each of exp 26
(treatment effect 0.1) and exp 27 (null), nt = 200, nc = 100, ne = 400, with SAMprior 2.0.0. SAMprior = the package
source, `codebase/packages/SAMprior/R/` (3.0.0). Versions 2.0.0 and 3.0.0 have identical `PS_prior`, `PS_prior.beta`,
`PS_prior.norm`, `SAM_weight.betaMix`, `SAM_weight.normMix`, `SAM_prior.betaMix` and `SAM_prior.normMix` (function bodies
deparsed and compared on Rockfish, 2026-10-27; 3.0.0 only rebuilt `get_OC()`).

## 1. Platform defaults = the RWD_lang setup

| Setting | Platform default (PS_SAM 1.0) | Where it comes from | SAMprior's own default | Why the platform uses it |
|---|---|---|---|---|
| Rows given to `PS_prior` | current controls (G = 1) and every external control (G = 0); current treated rows left out; treatment column A = 0 on every row; several external studies pooled into G = 0 | RWD_lang lines 120-125: `data_hybrid = data %>% filter(C == 1 \| E == 1) %>% mutate(A = 0, G = if_else(E == 1, 0L, 1L))` (one external source there) | none: the caller decides; the package example passes control rows only (`PS_SAM_data[PS_SAM_data$A == 0, ]`, `R/PS_prior.R` line 118) | same as RWD_lang and the package example: the PS compares current with external *controls*; treated patients would change P(current control \| x). Pooling several external studies is the platform's choice (RWD_lang had one) and is stated in the register's support boundaries |
| Covariates, PS model | every covariate listed in `participant_level.columns.covariates`, main effects, logistic regression (MatchIt `distance = "glm"`) | lines 127-128: `formula = 'G ~ X + X_cat'`, `distance = "glm"`; X and X_cat are all the covariates RWD_lang's simulation generates (`sim_data_func.R` lines 40-41, 76-77) | formula: none; distance `"glm"` (`PS_prior.R` lines 173-176) | RWD_lang used every available covariate as a main effect; the dataset's covariate list is the platform's only list (PSCL uses the same) |
| PS method | `Weighting`: ATT odds weights e / (1 - e) of the kept external controls | line 129: `ps.method = 'Weighting'` | `Weighting` (lines 178-180) | same. Matching (nearest 1:1, caliper 0.2 hard-coded, lines 264-265) is not exposed |
| Trimming (`trim`) | [0.1, 0.9]: external controls whose PS lies outside are dropped (bounds included); current controls are never dropped | line 131: `trim = c(0.1,0.9)` | [0.1, 0.9] (lines 201-206) | same. It is a parameter of the register entry, so it can be changed or run as a sensitivity grid (see the note below the table) |
| Kish effective sample size | n* = (sum w)^2 / sum w^2 over the kept external controls; weights rescaled to sum to n* | inside `PS_prior` (`PS_prior.R` lines 296-302 binary, 361-367 continuous); RWD_lang sets nothing else (no other ESS setting anywhere in the block) | the same, fixed | no choice to make; reported in `ps_diagnostics.weighting.kish_ess` |
| Informative prior | continuous N(ybar*, s*^2 / n*) with ybar* = sum w* y / sum w*, s*^2 = sum w* (y - ybar*)^2 / (n* - 1), reference scale s*; binary Beta(sum w* y, n* - sum w* y) | `PS_prior.norm` as called on lines 127-131; `PS_prior.R` lines 370-374 and 305-308 | the same code; note that the roxygen text promises an initial Beta(1, 1) for binary that the code does not add | follows the code. The engine refuses the binary case where the kept external controls are all responders or all non-responders (the Beta would be improper) |
| SAM weight | likelihood-ratio test (LRT), theta_h = mean of the PS prior; `prior_odds` absent (= 1) | lines 139-142 pass neither `method.w` nor `theta.h` | LRT and the informative prior's mean (`SAM_weight.R` lines 226-231, 293-298) | same. Since PS_SAM 1.1 (2026-10-29, Steve) `prior_odds` can be given: SAMprior's PPR weight 1 / (1 + R / odds), used in the matched-type-I comparison (`examples/oc_full/covariate_calib_v1`) |
| Data in the LRT | the current-control records, so the LRT's sigma is their sample sd | line 141: `data = data.control`, no `sigma` argument | with records and no sigma, `sigma <- sd(data)` (`SAM_weight.R` line 275) | same call with the records |
| delta, continuous | **0.2 x the current-control sd** | line 140: `delta = 0.2 * sigma` with `sigma = 0.5` (line 138), the simulation's residual SD (`sim_data_func.R` line 27: `sigma <- 0.5   # Noise std. dev`) | none: `delta` must be given | keeps RWD_lang's "0.2 outcome SDs". The platform does not know a residual SD, so it takes the observed current-control sd, its plug-in for the known SD everywhere. On the RWD_lang fixture the current-control sd is 0.627, so the default delta is 0.125 instead of RWD_lang's 0.1; give `delta` explicitly to reproduce RWD_lang |
| delta, binary | required, no default | none: RWD_lang ran continuous data only | none | no code fact to take a value from; the same rule as the platform's SAM: the analyst's clinical margin on the rate scale (example plans use the plan's clinical margin, 0.15) |
| Vague component (`nf_prior`) | the plan's `control_vague_prior` (example plans: N(0, (100 x current-control sd)^2) continuous, Beta(1, 1) binary) | line 143: `nf.prior = mixnorm(c(1,0,5))` = N(0, 5^2), the same prior RWD_lang gives the treatment arm (line 150) | continuous: unit-information N(theta_h, sigma^2) (`SAM_prior.R` lines 192-197); binary: Beta(1, 1) (line 147) | RWD_lang mixes in the analysis's vague prior, not SAMprior's unit-information prior; N(0, 5^2) is vague only on RWD_lang's scale (10 x its outcome SD 0.5), so the platform takes the plan's vague prior, which plays the same role on any scale. Then a SAM weight of 0 gives exactly NO_BORROW (tested). `nf_prior: {mean: 0, sd: 5}` reproduces RWD_lang exactly (tested) |
| `sigma` argument of `SAM_prior` | not passed | line 146 passes `sigma = 0.5` | used only to build the default vague prior (`SAM_prior.R` lines 192-198) | it has no effect in RWD_lang, because `nf.prior` is given and `RBesT::mixcombine` keeps the informative prior's reference scale |
| Posterior | RBesT `postmix` with the current-control records (standard error = sample sd / sqrt(n)) | line 149: `postmix(SAM.prior, data = data.control)` | — | same |
| Treatment arm, decision | the plan's `treatment_prior` and decision rules (not method settings) | line 150: N(0, 5^2) + treated records; line 152: `pmixdiff(post_theta_t, post_SAM, 0, lower.tail = FALSE) > 0.95` | — | plan-level settings in the platform; the fixture test sets them to RWD_lang's values |

**Trimming on the example data (code facts, 2026-10-27).** The PS is the probability of being a current control, fitted on
current + external controls, so its level follows the current : external ratio. On `synthetic_pscl_imbalanced_v1`
(50 current : 300 external controls) the default [0.1, 0.9] drops 140 of 300 external controls (Kish n* 119.1) and after
PS weighting the standardized mean differences are -0.05, -0.16, -0.07, -0.17 (x1-x4; before: 0.39, 0.58, 0.19, 0.42);
with `trim = [0.01, 0.99]` nothing is dropped (Kish n* 168.4) and they are 0.05, 0.05, 0.02, 0.02. On
`synthetic_pscl_balanced_v1` the default leaves x3 at -0.51 after weighting (0.00 with [0.01, 0.99]). In RWD_lang's
setting (100 : 400, fixture below) the default drops 178 of 400. The engine reports these numbers in `ps_diagnostics` and
warns when more than 20 % are trimmed or an |SMD| after weighting exceeds 0.1; `trim` stays at the RWD_lang value by
Steve's decision. Operating characteristics of both trims (2026-10-27, `examples/oc_demo_ps_sam/FINDINGS.md`): under
imbalance the default leaves a continuous control-mean bias of -0.216 (trim [0.01, 0.99]: +0.001); with 600 external
controls (true PS 0.077 < 0.1) it drops about 87% and 49-71 of 1000 fits fail, none with [0.01, 0.99].

## 2. The platform reproduces RWD_lang's block

`engines/tests/testthat/fixtures/rwd_lang_exp26_seed1.*` holds one dataset simulated by RWD_lang's own `sim_data()` (exp 26,
seed 1, nc = 100, X shift, no Y shift, treatment effect 0.1) in the platform's participant-level format, and the outputs of
RWD_lang's PS-SAM block run verbatim on it (lines 119-152, SAMprior 2.0.0, RBesT 1.8.2, MatchIt 4.7.2 from the
`RWD_survival` conda env; RWD_lang's own conda env "r" no longer exists). `test-ps-sam.R` runs the platform engine
(SAMprior 3.0.0, RBesT 1.12.0, MatchIt 4.8.1) with RWD_lang's settings (`delta = 0.1`, `nf_prior = {mean: 0, sd: 5}`,
treatment prior N(0, 5^2)) and gets the same informative prior N(-0.0317369, 0.0587904^2) with reference scale 0.592612,
222 of 400 external controls kept, SAM weight 0.194549, SAM prior, control posterior and treatment posterior to 1e-10;
P(mean difference > 0) agrees with RWD_lang's `pmixdiff` value 0.98805 within Monte Carlo error. With the platform
defaults instead, only delta changes (0.2 x 0.627 = 0.125); the PS prior is identical.

## 3. Package reference (SAMprior 3.0.0)

Round-1 draft of 2026-10-19, with the platform exposure added.

### PS step (`PS_prior`)

| Hyperparameter | Meaning | SAMprior default | Platform (PS_SAM 1.0) | How to choose / when to change |
|---|---|---|---|---|
| `formula` | `G ~ x1 + …`, G = 1 current, 0 external; fitted on the rows passed in `data` | required | every listed covariate, main effects; not a parameter | pre-specify all prognostic covariates; pass control rows only |
| `outcome`, `study`, `treat` | column names; external controls = `study == 0 & treat == 0` | required | set by the engine | — |
| `ps.method` | `"Weighting"` (ATT odds weights) or `"Matching"` | Weighting | Weighting; Matching not exposed | Weighting keeps more information; Matching is simpler to explain |
| `distance` | PS / distance model passed to MatchIt | `"glm"` (logistic) | glm; not a parameter | other MatchIt distances ("gam", "randomforest", "mahalanobis", …) only with a reason |
| `method`, `ratio` | MatchIt matching method and external controls per current control (Matching) | `"nearest"`, 1 | not used | — |
| caliper | maximum PS distance for a match (Matching) | 0.2, **hard-coded** | not used | cannot be changed without editing the package |
| `trim` | keep external controls with PS in [trim[1], trim[2]] (Weighting) | c(0.1, 0.9) | `trim`, default [0.1, 0.9] | absolute PS bounds; with n_ext ≫ n_cur most PS are small and many external controls are dropped (section 1): read the diagnostics, run trim as a sensitivity parameter |
| weight standardisation | w_i × n*/Σw so that the weights sum to Kish's n* | fixed | fixed | — |
| initial prior of the informative component | none: Beta(Σw*y, n* − Σw*y); normal N(ȳ*, s*²/n*) with s* the weighted SD | fixed | fixed; binary all-0 / all-1 refused | documented as Beta(1, 1) + data; see README |

### SAM step (`SAM_weight`, `SAM_prior`)

| Hyperparameter | Meaning | SAMprior default | Platform (PS_SAM 1.0) | How to choose / when to change |
|---|---|---|---|---|
| `delta` (δ) | clinically significant difference in the control rate (binary) or mean (continuous) | required | `delta`: binary required; continuous default 0.2 x current-control sd | the smallest control-arm difference that matters clinically; package examples 0.15–0.2 (binary), 0.3–0.5 σ (continuous); calibrate by simulation |
| `method.w` | LRT (likelihood ratio at θ_h ± δ vs θ_h) or PPR (posterior probability ratio) | LRT | LRT, or PPR when `prior_odds` ≠ 1 (since 1.1) | PPR when prior odds of conflict are to be stated |
| `prior.odds` | prior odds for PPR | 1 | `prior_odds`, no default (absent = LRT; since 1.1, 2026-10-29) | below 1 borrows less; as δ → 0 the weight tends to odds / (1 + odds) instead of 1/2 |
| `theta.h` | the external estimate the test centres on | mean of the informative prior | the same; not a parameter | keep |
| binary clipping | θ_h ± δ clipped to [0.01, 0.99] in the LRT | fixed | fixed | matters only near 0 or 1; it makes δ = 1 give a weight of 1 |
| `nf.prior` | vague component | Beta(1, 1) (binary); unit-information N(θ_h, σ²) (continuous) | `nf_prior`, default the plan's `control_vague_prior` | section 1 |
| `weight` | mixture weight passed to `SAM_prior` | from `SAM_weight` | from `SAM_weight` | fix it only for sensitivity analyses |
| decision cutoff | posterior probability threshold for "treatment better" | — | the plan's decision rules | calibrate type I error under no conflict with `calibrate_cutoff_bin_2arm` / `_cont_2arm`; evaluate with `get_OC` / `eval_oc_*` (not done for PS-SAM yet) |

## Exact smoke-test settings (2026-10-19)

`synthetic_pscl_imbalanced_v1`, control rows; Weighting with `trim = c(0.1, 0.9)`, glm distance; Matching `nearest`,
`ratio = 1`; `SAM_weight(delta = 0.2, method.w = "LRT")` on the 50 current controls (22 responders); vague Beta(1, 1);
treatment arm Beta(1, 1); 20 000 Monte Carlo draws for P(RD > 0); seed 20261019. The weighting numbers are reproduced by the
platform engine in `engines/tests/testthat/test-ps-sam.R` ("the binary smoke-test numbers …").
