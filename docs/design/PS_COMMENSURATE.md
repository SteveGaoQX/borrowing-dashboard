# PS_COMMENSURATE: propensity score commensurate prior (binary)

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

## Decisions and where each is implemented and checked

| Decision | Source | Code | Test |
|---|---|---|---|
| One method with both routes, weighting by default | Steve 2026-12-20 ("在方法里面提供两种选项，默认用加权") | register `PS_COMMENSURATE` param `route`; `PS_COMMENSURATE_MATCHED` removed | `test-ps-commensurate.R` check 1 |
| Weights add up to the number of external controls (paper); Kish as an option | Steve 2026-12-20 ("Kish 的有效人数这个也可以存起来，我觉得可以作为一个选项") | `ps_commensurate_weights` | check 2 |
| Matching as the authors' code; MatchIt underneath | Steve 2026-12-20 ("跟作者在作者的代码一样吧") | `ps_commensurate_match` | check 2 |
| Wrap psborrow2 | Steve 2026-12-20 (survival: "直接包一下就好了"; binary follows the same wrapper) | `commensurate_psborrow2_fit(pf, weights)` | check 1 |
| Check plan: four items | Steve 2026-12-20 (item 4: "可以的") | — | checks 1–4 |

## 没做的、和原文对不上的

This section is the same text as the method card `borrowing_review/method_cards/ps_commensurate/binary_continuous.md`;
everything not done for this method is recorded here and nowhere else in the repository.

1. **没做**：continuous。原文只有 binary。
2. **还没做**：survival（你 12-20 定了做，包 psborrow2 的三种 model，默认 piecewise exponential）。要先把卡 3 的 survival commensurate wrapper 拆出一个能收每人权重的函数，等卡 3 的小 PR 合了再接。
3. **和原文不同**：原文 treatment 组用自己的 $\theta_E\sim\mathrm{Beta}(1,1)$；包 psborrow2 后 treatment 是 logistic model 里的系数 $\beta\sim N(0,100^2)$。样本量不太小时两者差别很小。
4. **没做**：原文文字里的 matching（greedy nearest 1:1，treated 配全部 control）。照你定的用作者代码的配法（optimal，全部 current 配 historical）。
5. **没做**：原文 §2.4.7 再乘 SS/N_CH、把借用缩到指定人数。默认合计等于 historical 人数，另有 Kish 选项。
6. **没做**：原文 §2.2.1.1 按 outcome 选门槛删 historical 的 trimming（频率学派的做法，原文也没和 commensurate prior 一起用）。
7. **照作者代码**：matching 随机留 N_E − N_CD 个人，结果依赖 seed；seed 用计划里的，结果里报了留下几个。
8. **没做**：Studio 的比较页（compare-all）用默认设置跑（加权、合计等于 historical 人数、τ ~ Gamma(1, 1)），没有参数栏；route、weight_scale、τ 的 prior 目前只能通过 agent 或 plan 改。
9. **和 COMMENSURATE 一样**：多个 historical study 合成一个 external 组。
