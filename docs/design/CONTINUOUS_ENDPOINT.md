# Continuous endpoint, stage 1 (2026-10-26)

Steve asked (2026-10-26) why the method integration had stopped at the checklist. The dashboard ran every method on
binary data only, while the checklist already held validated continuous code for RMAP, SAM and PSCL. Stage 1 adds the
continuous endpoint end to end (dataset, plan, register, R engines, result, comparison block, runner gates, the agent's
planning tools) for the methods whose continuous version is either closed form or validated through the official package:

| Method | Continuous engine | Check (engines/tests/testthat/test-continuous.R, tests/test_continuous.py) |
|---|---|---|
| NO_BORROW, FULL_POOL, PP_FIXED | closed form, normal likelihood with known (plug-in) variance | posterior, prior and prior ESS equal the closed form to 1e-12; a0 = 0 / 1 equal the anchors |
| RMAP | RBesT `gMAP(cbind(mean, se) ~ 1 | study, weights = n, family = gaussian)` → `automixfit` → `robustify` → `postmix` | RBesT normal-endpoint article (Crohn's disease, sigma = 88, its tau and intercept priors, robust weight 0.2 at mean -50): prior and posterior mixtures through the engine equal the direct RBesT calls with the same seed to 1e-10; decision probabilities within Monte Carlo error of `RBesT::pmixdiff`; ESS equals `RBesT::ess` |
| SAM | SAMprior `SAM_weight.normMix` (summary-data LRT) + `SAM_prior.normMix` + RBesT `postmix` | weight equals `SAM_weight` and 1 / (1 + R) with the closed-form normal LRT to 1e-10, and `SAM_weight` on the raw current-control records to 1e-8; prior equals `SAM_prior`, posterior equals `postmix` |
| PSCL | psrwe `psrwe_compl(outcome_type = "continuous")` | estimates, SEs, Wald limits, per-stratum A_s and lambda_s equal the independent `pscl_reference(outcome_type = "continuous")` to 1e-12; total_borrow = 0 is the post-stratified current-only analysis |

Not in stage 1: NPP, DISCOUNT_PRIOR, TEST_THEN_POOL and COMMENSURATE for continuous data (the R runner refused them
with a clear message, the register listed only binary for them; added in stage 3, at the end); the operating-characteristics simulator; the
per-(method, endpoint) MCP tools. The Shiny pages and the planning prompt followed the same day (stage 2, at the end).
Survival comes after continuous; its estimand (which log HR, or RMST) is still open (docs/design/AGENT_DESIGN.md Q3).

## Data

- `endpoint.type = "continuous"`. Each arm (current treatment, current control, every historical control study) is
  `{n, mean, sd}` with n >= 2 and sd > 0. Participant-level records, when given, carry a numeric outcome and must agree
  with the arm summaries (n exactly, mean and sd to 1e-6 relative); with several historical studies they need a study
  column.
- The sampling SD of each arm is treated as known and equal to its observed sd (plug-in), so an arm mean has standard
  error sd / sqrt(n). This is the convention of RBesT's gaussian family (response = mean and its standard error).
- Two reference scales, each where its source package puts it:
  - **sigma_ref = the current-control sd**: the unit of every ESS in the cross-method comparison block and of the power
    prior's own ESS (an ESS of 10 means the information of 10 current-control patients), so that all methods are read
    on one scale.
  - **sigma_h = sqrt(sum n_h / sum(1 / se_h^2))**, RBesT's reference scale of a gaussian gMAP fit computed from the
    historical arms: RMAP and SAM use it for their unit-information components and their own ESS, as RBesT and SAMprior
    do. This is what makes the RBesT article reproducible through the engine (sigma_h = 88 for the Crohn data, while
    the current-control sd is 62.2). Each ESS entry says in its note which scale it uses.

## Estimand and priors

- Quantities: `mean_control`, `mean_treatment`, `mean_difference` (treatment minus control; `endpoint.direction` says
  whether higher is better). Decision rules use the same names.
- Priors are `{dist: normal, mean, sd}`. The treatment arm uses its prior and the current treatment data only
  (conjugate normal). `control_vague_prior` is the no-borrowing control prior and the vague end of the ESS scale; example
  plans and the agent's defaults use N(0, (100 sigma_ref)^2), which is flat on the scale of the data.
- `clinical_margin` is on the mean scale (SAM's delta); example plans default to sigma_ref / 2.

## Methods

- **Power prior (NO_BORROW a0 = 0, FULL_POOL a0 = 1, PP_FIXED)**: control prior precision
  1/s0^2 + sum_h a0_h n_h / sd_h^2 and mean (m0/s0^2 + sum_h a0_h n_h ybar_h / sd_h^2) / precision; the current
  control adds n_c / sd_c^2. Prior ESS = sigma_ref^2 x prior precision (`normal_precision_sigma_ref`). The BayesPPD
  cross-check engine stays binary.
- **RMAP**: `beta_prior` and `tau_prior` are in data units. Defaults when not given: tau ~ HalfNormal(sigma_h / 2), the
  article's conservative choice; intercept prior N(0, (100 sigma_h)^2), effectively flat (RBesT's own default is
  N(0, (100 tau_guess)^2) with tau_guess = max(sigma_h / 10, sd of the study means), which is only 100 units wide for a
  single study; the article uses the unit-information N(0, sigma^2)). The robust component is RBesT's unit-information
  normal N(robust_mean, sigma_h^2 / robust_n); robust_mean defaults to the MAP prior mean (RBesT's default; the article
  recommends choosing it explicitly). Unlike binary, any robust_mean is allowed: the ELIR ESS of a normal component is
  always defined. ESS (elir, moment, morita) is `RBesT::ess(sigma = sigma_h)`.
- **SAM**: informative prior = the pooled normal (precision-weighted historical means) or the MAP mixture; weight
  w = 1 / (1 + R) from SAMprior's summary-data likelihood-ratio test at margin delta with the current-control mean, n
  and sd (method LRT, prior odds 1); non-informative component = SAMprior's default unit-information prior
  N(theta_h, sigma_h^2) unless `nf_prior` is given. (Binary SAM uses the plan's vague Beta prior instead, which is
  SAMprior's uniform default when it is Beta(1, 1).)
- **PSCL**: as for binary with `outcome_type = "continuous"`: psrwe's composite-likelihood estimate in each stratum is
  the closed form (n_1 ybar_1 + A_s ybar_0) / (n_1 + A_s), jackknife SE where external controls are borrowed and
  sd / sqrt(n) elsewhere; frequentist estimate, SE and Wald interval, reported as `mean_*`.

## Common currency (comparison block)

The effective control prior is a normal mixture `{weight, mean, sd}`. ELIR ESS = `RBesT::ess(mix, "elir", sigma =
sigma_ref)`; for a single normal it equals sigma_ref^2 / sd^2, so a common a0 is exactly the borrowed fraction. The
vague end is `control_vague_prior`, the full-pooling end is the a0 = 1 power prior. The prior-predictive check of the
current-control mean uses the mixture N(m_k, s_k^2 + se_c^2): p_lower = P(Y <= ybar_c), p_upper = 1 - p_lower,
two-sided = min(1, 2 min(p_lower, p_upper)). The block carries `sigma_ref`. At run level (src/dynborrow/compare.py)
`position_control_estimate` is the control-estimate position for both endpoints (`position_p_control` stays the binary name).

## Register

Methods keep one `method_id` across endpoints. `endpoints` lists both, and a method whose parameters differ by endpoint
carries `params_schema_by_endpoint: {continuous: ...}` (PP_FIXED, RMAP, SAM; stage 3 adds TEST_THEN_POOL and DISCOUNT_PRIOR); the plain `params_schema` stays the binary
one. `validate_params(method_id, params, endpoint)` picks the schema; the gate refuses a plan whose quantities or priors
do not belong to the dataset's endpoint, and a method without that endpoint. Register-engine parity
(tests/test_register_engine_parity.py) covers the continuous engines: RMAP and PP_FIXED read exactly their continuous
parameters; continuous SAM leaves out the same MAP-branch settings as binary SAM (n_components, mcmc).

## Examples

- `examples/datasets/rbest_crohn.json`: RBesT::crohn (6 placebo arms, sd 88 as in the article) with the article's trial
  (active -29.2, se 14.0, n 39; placebo -63.1, se 13.9, n 20; arm sd = se x sqrt(n)); lower is better.
- `examples/datasets/synthetic_pscl_continuous_imbalanced_v1.json` (+ participants CSV): the PSCL covariate scenario with
  an identity-link outcome (residual SD 6, treatment effect 3, external covariates shifted 0.5 SD); truth in closed form.
- Both are written by `scripts/make_examples.py` (continuous section at the end).

## Stage 2: pages and prompts (2026-10-26)

- Data page: the summary tiles show means (current arms, the precision-weighted historical mean, the gap in
  current-control SDs), the chart shows observed means with 95% intervals (arm sd treated as known), the historical
  table shows n, mean and sd. Both continuous examples are in the picker, and the default request follows the endpoint.
- Results page: forest plots of the mean difference (zero line; the synthetic truth when the dataset has one) and of
  the control mean; the aligned-estimates grid and the CSV export use control mean / mean difference, printed to the
  precision of each interval; the SAM delta slider runs from 0.05 to 1.5 current-control SD in outcome units, and the
  grid keeps the configuration's own delta instead of re-running a rounded copy of it. The PSCL diagnostics need no change.
- Methods page: the endpoints each method runs on, and for PP_FIXED, RMAP and SAM the continuous parameter table next
  to the binary one (long parameter descriptions now wrap inside their column).
- Agent: planning prompt `planning-v0.4` (estimand, priors, decision direction and parameters by endpoint; which
  methods run on continuous data); the explanation prompt speaks of counts or means. Run against Claude Opus 5.5
  (effort high) on 2026-10-27: 10 continuous benchmark requests (`benchmark/requests_continuous.yaml`) scored 1.00, the
  binary set again 1.00 with this prompt, and the explanations of both continuous example runs passed the number check
  (docs/EVALUATION.md §3).
- Checked on Rockfish: `tests/test_app_continuous.py` (7 tests) with the full suites, and the pages clicked through on a
  compute node (`rockfish/run_app.slurm` + an ssh tunnel): the Crohn and the continuous PSCL examples from data to
  results and sensitivity grids, the Methods page, and a binary dataset for comparison.
- Review before pushing (four self-checks, and Codex on the change and on the fixes, 2026-10-26): continuous outcomes
  keep their digits in any units (the CSV export to 10 significant digits, the grid to the precision of each interval,
  hover labels to 4 significant digits, the agents' numbers to at least 6 significant digits, and the explanation check
  reads e-notation such as 3.1461e-06 and compares to half a unit of the last quoted digit at any scale; Codex found the
  export rounding and then the checker gap); the pooled
  historical mean is precision-weighted on the Data page and in what the agents see (it was n-weighted there); a run
  whose configurations all failed keeps the endpoint's column names. The binary pages were compared with the version
  before stage 2 on the three tracked example runs (tables, CSV export, figures, slider grids): unchanged except the
  axis title of the control-rate forest plot ("control response rate" instead of "p control").

## Stage 3: TEST_THEN_POOL and DISCOUNT_PRIOR (2026-10-27)

Steve asked for the continuous versions of the four methods that still ran on binary data only ("全做", 2026-10-27);
this part adds two of them (NPP and COMMENSURATE follow). Same conventions as stage 1: the arm sds are known (plug-in),
every ESS in the comparison block counts current-control patients (sigma_ref), priors are in outcome units, and
`control_vague_prior` is the no-borrowing prior. Both methods pool the historical arms first, as their binary versions
pool the counts: precision-weighted mean m_h with standard error se_h = 1 / sqrt(sum n_h / sd_h^2), the likelihood of one
common mean from all historical arms. Engines: `engines/R/23_engines_continuous_stage3.R`; the binary entry points hand
over when the endpoint is continuous; the dispatcher refuses the binary-only bayesDP engine with a clear message.

| Method | Continuous version | Checked against (engines/tests/testthat/test-continuous-*.R, tests/test_continuous_methods.py) |
|---|---|---|
| TEST_THEN_POOL | two-sided z-test of the current control mean against m_h, z = (ybar_c - m_h) / sqrt(se_c^2 + se_h^2); p > alpha_test pools (precision-weighted mean of all control arms, the maximum-likelihood estimate of one common mean), otherwise ybar_c alone; Wald z intervals; decision rules as one-sided Wald z-tests; the only parameter is alpha_test | closed form to 1e-12; the WOW project's `TestAndPool_normal` (`codebase/own_projects/WAIC_gated/func/TAP_function.R`) to 1e-10: p-value, decision, pooled and unpooled control mean and SE; alpha_test = 0 / 1 equal FULL_POOL / NO_BORROW with a flat vague prior; pooling stops exactly where \|z\| crosses qnorm(1 - alpha_test / 2); several arms with different sds pool by precision |
| DISCOUNT_PRIOR | p_hat = 2 min{P(theta_c < theta_h), P(theta_c > theta_h)} from the independent normal posteriors of ybar_c and m_h under `control_vague_prior`, in closed form (with a flat vague prior it is the test-then-pool p-value); alpha = alpha_max F(p_hat) as for binary; control prior = the vague prior times the pooled historical likelihood raised to alpha, i.e. PP_FIXED with a0 = alpha; engine analytic only | closed form to 1e-12; fix_alpha = PP_FIXED and alpha_max = 0 = NO_BORROW to 1e-12; Monte Carlo p_hat within Monte Carlo error; bayesDP `bdpnormal(method = "fixed")`, see below |

**What the continuous test-then-pool rests on.** Viele et al. (2014, Section 2.1 item 4 and Section 2.3) define
test-then-pool for any control parameter: test H0: current = historical, pool if not rejected, otherwise analyse the
current trial alone; they work the binary case. The engine applies the same equality test to the mean; with the
known-sd convention it is a z-test, the test of Steve's WOW code (`TestAndPool_normal`), which the engine reproduces.
Li, Liu & Snavely (2020, Pharm Stat 19:498-517), which the checklist names for the continuous case, is not on this Mac
and was not read; a 2026 preprint citing it (arXiv 2603.11867) describes it as replacing the equality test with an
equivalence test. That variant is not implemented (A14 to-do, together with the binary equivalence variant).

**bdpnormal and the variance.** bayesDP 1.3.8 (`posterior_normal`) gives each arm the posterior under p(mu, sigma^2)
proportional to 1 / sigma^2: sigma^2 ~ Inv-Gamma((N - 1) / 2, (N - 1) s^2 / 2) and mu | sigma^2 ~ N(ybar, sigma^2 / N), so
the posteriors of the means are t(N - 1) and the discounted posterior mixes the conjugate normal update over the variance
draws; the engine treats the sds as known. The cross-check therefore has two parts. (a) Every arm's n multiplied by
10^4 and its sd by 100: the standard errors are unchanged and the variances are pinned, and bdpnormal equals the engine
within Monte Carlo error (p_hat, alpha as the same function of p_hat, and the control posterior mean and sd at
bdpnormal's alpha; 200,000 draws; four scenarios, three discount functions, one with two historical arms fed to
bdpnormal as their precision-weighted pool). (b) On the data as given bdpnormal equals the exact t-based quantities: its
p_hat equals 2 min{P, 1 - P} with P computed by numerical integration over the two t posteriors, and with no borrowing
its posterior sd of the control mean is sqrt((N - 1) / (N - 3)) times the known-sd one. So the variance treatment is the
only difference. Its size: one historical arm (n 150, sd 4, mean 11.6) and a current control (n 30, sd 4.2, mean 10.4)
give p_hat 0.1499 with known sds, 0.1599 with t posteriors (bdpnormal 0.1589), hence alpha 0.746 vs 0.805 with the
default Weibull; with n 12 and 40 the p_hats are 0.5585 / 0.5735 and both alphas are 1. The known-sd answer is a little
more cautious about borrowing when arms are small and narrower with no borrowing (by the t factor, 1.036 at n = 30).
