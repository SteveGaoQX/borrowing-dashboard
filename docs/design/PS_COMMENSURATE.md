# PS_COMMENSURATE: propensity score commensurate prior (binary and survival)

Register entry `PS_COMMENSURATE` 1.0 (review row B6). Method: Wang, Lu, Lin, Li, Yue (2022), the IPTW and matched
commensurate priors for augmenting the control arm with real-world data (binary outcome). Code:
`engines/R/36_engine_ps_commensurate.R`, which reuses the psborrow2 wrapper of COMMENSURATE
(`commensurate_psborrow2_fit()` in `engines/R/19_engine_commensurate.R`, with one likelihood weight per patient row).

## What the engine computes

1. Propensity score of current-trial membership: main-effects logistic regression on the listed covariates, all current
   patients (both arms) against the external controls.
2. `route = "weighting"` (default): every external control kept, its log-likelihood multiplied by w = e / (1 − e),
   rescaled so the weights add up to the number of external controls (`weight_scale = "n_external"`, Wang 2022 §2.2.1)
   or to their Kish effective sample size (`weight_scale = "kish"`). Current patients have weight 1.
3. `route = "matching"`: as the authors' code (AugRCT `psmatch`): optimal 1:1 matching of all current patients to external
   controls on the PS (MatchIt `method = "optimal"`, optmatch), then N_E − N_CD of the matched external controls kept at
   random with the plan's seed, each with weight 1; the others 0.
4. psborrow2's hierarchical commensurate prior on the patient rows (`borrowing_hierarchical_commensurate`, `weight_var`),
   no covariates in the outcome model (as the paper): logit p = α_c or α_ext for current or external controls, plus β for
   treatment; α_c ~ N(α_ext, 1/τ). Defaults as the paper: τ ~ Gamma(1, 1) (the paper's σ² ~ IG(1, 1)), α_ext ~ N(0, 100²);
   β ~ N(0, 100²). CmdStan, 4 chains × 2000 kept draws, adapt_delta 0.99, seed from the plan.
5. p_control = plogis(α_c), p_treatment = plogis(α_c + β), their difference; decision probabilities are shares of the
   draws. τ's posterior, R-hat, ESS and divergences are in `borrowing.conflict_diagnostics`; step 1 (route, weight total,
   Kish size, number kept, PS quantiles, SMD before and after) in `conflict_diagnostics.ps_step`.

## Limits the engine enforces

- Binary only. At least one covariate; no covariate may be a record column (outcome, arm, source, study, id); external
  patients must have individual records.
- Matching: N_E > N_CD (otherwise nothing is kept), and at least as many external controls as current patients (1:1
  matching of every current patient). The run stops and suggests the weighting route.
- The PS regression must converge, and the covariates must not separate current and external patients (non-overlapping PS ranges, or fitted PS at 0 or 1): glm can report convergence under separation, and weights rescaled to a fixed total would then borrow fully from external controls with no overlap.
- Patients who all share one PS (a constant covariate leaves only the intercept) are full overlap, not separation. When the PS vary, ranges that only touch at one end are refused too: that is quasi-complete separation (for example a subgroup of current patients with no external patient), where glm can converge with fitted PS just inside the 0/1 guard.
- `conflict_diagnostics.n_external_pooled` counts the external controls in the fit (weight > 0: all of them when weighting, the N_E − N_CD kept when matching); `n_external_cohort` counts every external control with records.
- The SMDs compare the external controls with all current participants (both arms), the population the PS is fitted on; Studio's SMD plot and cautions name that population and say "after matching" for the matching route.
- Studio reads the PS diagnostics from `borrowing.ps_diagnostics` (SMD before and after, weights and Kish size, PS histogram); the method is labelled "PS-weighted or matched".

## Survival (PS_COMMENSURATE 1.1)

Code: `engines/R/37_engine_ps_commensurate_survival.R`; tests: `engines/tests/testthat/test-ps-commensurate-survival.R`.
The paper has the binary model only; the survival version follows psborrow2's PS-weighted survival example (vignette
`propensity_scores`: IPTW weights, hierarchical commensurate prior, survival outcome, tau ~ Gamma(0.01, 0.01)).

1. Records: the survival participant records read as PSKM reads them (`survival_records_frame`: time, event, arm, source
   and the covariates; every external study as participant records). Follow-up beyond the last time break is censored
   there. pem only: psborrow2 splits the rows at the cut points and needs every time above 0, so a patient censored at
   time 0 (no exposure, no event: nothing in the likelihood) is left out of the fit but stays in step 1; an event at
   time 0 is refused for pem (choose exponential).
2. Step 1 is the binary one unchanged: `ps_commensurate_ps`, then `ps_commensurate_weights` (weighting, default) or
   `ps_commensurate_match` (matching).
3. Step 2, psborrow2 with one row per patient and its weight (`weight_var`); current control log hazard
   ~ N(external log hazard, 1/tau); treatment hazard = control hazard x exp(beta) (proportional hazards); no covariates in
   the outcome model. `model`:
   - `pem` (default): `outcome_surv_pem` with cut points at the dataset's inner time breaks, one pair of log hazards per
     interval, one tau. psborrow2 0.0.5.1 centres the external hazards on the current ones on this route, so the flag is
     passed reversed (current rows `ext = 1`), as COMMENSURATE_SURV does; the weighted events and exposure per interval
     that psborrow2 builds are checked against the records before every fit (`commensurate_survival_check_mapping`).
   - `exponential`: `outcome_surv_exponential`, one constant hazard per source (psborrow2's own direction: current
     centred on external).
   - `weibull_ph`: `outcome_surv_weibull_ph`, one shape for everyone, shape ~ Exponential(rate 1e-4) (the vignette's).
4. Defaults: tau ~ Gamma(0.01, 0.01) (a given tau or baseline prior without `dist` is read as Gamma / normal); external log hazard N(0, 10^2) (COMMENSURATE_SURV's); log HR prior from the
   estimand's `log_hr_prior`; MCMC as COMMENSURATE_SURV (`commensurate_survival_params`: 4 chains, 1000 warmup,
   n_draws kept, adapt_delta 0.99).
5. Summaries: RMST and survival at t* of both arms and the log HR from the one fit (`assemble_survival`). pem and
   exponential hazards are constant within the dataset's intervals. The Weibull hazard goes in on the survival curves'
   grid (40 steps to the last break, the breaks and t*), each step's hazard set so the cumulative hazard is exact at
   every grid point: survival at t* and on the curves is exact. RMST at t* comes from the Weibull closed form,
   lambda^(-1/k) / k * Gamma(1/k) * P(1/k, lambda t^k) (`ps_commensurate_weibull_rmst`, passed to `assemble_survival`
   as `rmst`), on the log scale from log(lambda). When the cumulative hazard lambda t^k at t* is below 1e-8 (also when it
   underflows to 0, e.g. a very large shape with t* below 1) the same quantity comes from its series,
   t * exp(-x) * (1 + x/(a+1) + x^2/((a+1)(a+2))) with a = 1/k, so RMST tends to t*. Checked against numerical
   integration to 1e-8 for shapes 0.3 to 4, small and large lambda, to 1e-12 on both sides of the 1e-8 switch, and in
   the limits (lambda = 1, k = 1100, t* = 0.5 gives 0.5; overflow gives Gamma(1 + 1/k) lambda^(-1/k)). The log-HR definition shown with the result names the fitted model (its own treatment coefficient).
6. Refused with the reason: an unknown model, tau_fixed, pem with one interval, no patient followed into the last
   interval (pem; also at the plan gate, `survival_param_issues`), an event at time 0 (pem and Weibull), and every step-1 refusal of the binary version.

Checks (test-ps-commensurate-survival.R): (1) each model's draws equal a direct psborrow2 fit with the same rows, weights
and seed, survival at t* recomputed by hand; with every external weight 1, pem agrees with COMMENSURATE_SURV within Monte
Carlo error; (2) step 1 on the survival records equals glm / MatchIt, and the weighted interval totals equal the
dataset's interval summaries; (3) every external weight 0 equals psborrow2 `borrowing_none` within Monte Carlo error;
(4) the refusals above. Also: the Weibull closed-form RMST against numerical integration, and the result's RMST shape by shape; a patient censored at time 0 under pem gives the fit
without that row; a prior without `dist` gives the default's draws; Python -> R -> result schema for weibull_ph and
exponential and pem (`tests/test_ps_commensurate.py`).

## Decisions and where each is implemented and checked

| Decision | Source | Code | Test |
|---|---|---|---|
| One method with both routes, weighting by default | Steve 2026-12-20 ("在方法里面提供两种选项，默认用加权") | register `PS_COMMENSURATE` param `route`; `PS_COMMENSURATE_MATCHED` removed | `test-ps-commensurate.R` check 1 |
| Weights add up to the number of external controls (paper); Kish as an option | Steve 2026-12-20 ("Kish 的有效人数这个也可以存起来，我觉得可以作为一个选项") | `ps_commensurate_weights` | check 2 |
| Matching as the authors' code; MatchIt underneath | Steve 2026-12-20 ("跟作者在作者的代码一样吧") | `ps_commensurate_match` | check 2 |
| Wrap psborrow2 | Steve 2026-12-20 (survival: "直接包一下就好了"; binary follows the same wrapper) | `commensurate_psborrow2_fit(pf, weights)` | check 1 |
| Check plan: four items | Steve 2026-12-20 (item 4: "可以的") | — | checks 1–4 |
| Survival: wrap psborrow2, three models, default piecewise exponential on the time breaks | method card `ps_commensurate/survival.md`, decisions 1–2 | `37_engine_ps_commensurate_survival.R` param `model` | survival check 1 |
| Survival tau ~ Gamma(0.01, 0.01) by default | Steve 2026-12-20 ("那我觉得 C 吧，C 用 C") | `PS_COMMENSURATE_SURV_DEFAULTS` | survival check 1 |
| Survival checks: the same four as binary | Steve 2026-12-20 ("可以，照这四条做") | — | survival checks 1–4 |

## 没做的、和原文对不上的

This section is the same text as the method card `borrowing_review/method_cards/ps_commensurate/binary_continuous.md`;
everything not done for this method is recorded here and nowhere else in the repository.

1. **没做**：continuous。原文只有 binary。
2. **survival 照 psborrow2 做**：原文没有 survival；包 psborrow2 的三种 model（默认 piecewise exponential），τ 默认 Gamma(0.01, 0.01)，见上面 Survival 一节。
3. **和原文不同**：原文 treatment 组用自己的 $\theta_E\sim\mathrm{Beta}(1,1)$；包 psborrow2 后 treatment 是 logistic model 里的系数 $\beta\sim N(0,100^2)$。样本量不太小时两者差别很小。
4. **没做**：原文文字里的 matching（greedy nearest 1:1，treated 配全部 control）。照你定的用作者代码的配法（optimal，全部 current 配 historical）。
5. **没做**：原文 §2.4.7 再乘 SS/N_CH、把借用缩到指定人数。默认合计等于 historical 人数，另有 Kish 选项。
6. **没做**：原文 §2.2.1.1 按 outcome 选门槛删 historical 的 trimming（频率学派的做法，原文也没和 commensurate prior 一起用）。
7. **照作者代码**：matching 随机留 N_E − N_CD 个人，结果依赖 seed；seed 用计划里的，结果里报了留下几个。
8. **没做**：Studio 的比较页（compare-all）用默认设置跑（加权、合计等于 historical 人数、τ ~ Gamma(1, 1)），没有参数栏；route、weight_scale、τ 的 prior 目前只能通过 agent 或 plan 改。
9. **和 COMMENSURATE 一样**：多个 historical study 合成一个 external 组。
