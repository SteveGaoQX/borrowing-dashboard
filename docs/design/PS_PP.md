# PS_PP: propensity-score-integrated power prior (binary, continuous)

Register entry `PS_PP` 1.0 (review row B1). Method: Wang et al. (2019), J Biopharm Stat 29:731–748 (single arm); Lu et
al. (2022), J Biopharm Stat 32:158–169 (control arm of an RCT). Code: `engines/R/35_engine_ps_pp.R`, which wraps the
authors' package psrwe (3.2-2).

## What the engine computes

1. Propensity score of current-trial membership: logistic regression on the listed covariates (main effects), psrwe
   `psrwe_est(ps_method = "logistic")`.
2. `n_strata` strata (default 5) at quantiles of the PS of **all current participants, both arms**
   (`stra_ctl_only = FALSE`); external controls outside the current PS range are trimmed (`trim_ab = "both"`).
3. Borrowing: `psrwe_borrow(total_borrow = A, method = "distance")`, the same strata and amounts as PSCL. A is split over
   strata in proportion to the PS overlap of current and external controls, capped at each stratum's external count;
   the fixed power in stratum s is a_s = A_s / n_ext,s.
4. `psrwe_powerp(prior_type = "fixed")`: in each stratum the external controls' likelihood is raised to a_s. Binary:
   Beta(1, 1) initial prior. Continuous: normal likelihood, external SD treated as known, current SD half-Cauchy(0, 2.5).
   The treated arm has the same model without borrowing. Stan, 4 chains, 1000 warmup, adapt_delta 0.95, at least 1000
   kept draws per chain (more when the plan asks for more draws), seed from the plan.
5. Strata combined with psrwe's weights: control by current controls, treatment by current treated, difference by all
   current participants per stratum. The draws are taken in chain order (see item 6 below).
6. Decision probabilities are shares of the draws, with a Monte Carlo SE from the chains; the Monte Carlo SE of the mean difference (from the chain-ordered draws) is in the result's provenance, as for the other MCMC engines. Max R-hat, min n_eff and
   divergent transitions over both fits are in `borrowing.conflict_diagnostics`; Studio's sampling-convergence check reads
   them (R-hat above 1.05 or any divergence is flagged).
7. PS diagnostics (strata table with a_s as `lambda`, SMD before and after, PS histogram, trimmed counts) come from the
   same code as PSCL (`pscl_diagnostics`).

## Limits the engine enforces

- Every stratum needs at least 10 external controls, and at least one current control and one current treated patient;
  otherwise the run stops before psrwe is called, says which stratum, and asks for fewer strata. psrwe's Stan model puts
  a Dirichlet on the strata's borrowing shares, and the distance allocation gives a stratum with fewer than 10 external
  controls a share of 0, so psrwe itself would fail there with no explanation.
- A measured overlap of 0 in any stratum stops the run for the same reason.
- At least one covariate is needed (the PS is fitted on them); external patients must have individual records.
- A is required and at least 0. A = 0 is the stratified analysis without borrowing.

## Decisions and where each is implemented and checked

| Decision | Source | Code | Test |
|---|---|---|---|
| One method under this name: the stratified psrwe method of Wang 2019 / Lu 2022 | Steve 2026-12-20 ("这个名字下面只留哪一个方法 选A") | register entry `PS_PP`; beastt and psborrow2 not wired | `test_ps_pp.py::test_register_entry` |
| Wrap `psrwe_powerp`, stop small strata before calling it, give the reason, suggest fewer strata | Steve 2026-12-20 ("做engine，B") | `engine_ps_pp_psrwe`, `ps_pp_check_strata` | `test-ps-pp.R` "refuses what psrwe_powerp cannot sample" |
| Strata on all current participants; distance allocation only | PSCL decisions (Steve 2026-12-18, card) | `psrwe_est(stra_ctl_only = FALSE)`, `psrwe_borrow(method = "distance")` | `test-ps-pp.R` check 2 (same pipeline as a direct psrwe call) |
| A prefilled min(0.8 n_C, n_E), same rule as PSCL | Steve 2026-12-18 for PSCL ("A 默认预填零点八 NC"); card 12-20 | `screening.example_values`, `ANALYST_CHOICES`; Studio prefills it; the agent takes it from `list_methods` (prompt v0.18, rule 3 exception) | `test_ps_pp.py::test_compare_all_prefills_A_with_the_PSCL_rule` |
| Status validated, checked by: closed form (binary), identical to psrwe, A = 0 = no borrowing, input refusals; Wang tables not rerun | Steve 2026-12-20 ("3. Validated"; check plan "可以的……你可以先这么检查吧") | — | `test-ps-pp.R` checks 1–3 and refusals |

## 没做的、和原文对不上的

This section is the same text as the method card `borrowing_review/method_cards/ps_power_prior/binary_continuous.md`;
everything not done for this method is recorded here and nowhere else in the repository.

1. **没做**：Psioda 2025（beastt）不放进 Studio（你 12-20 选 A）。
2. **没做**：Lu 2022 每个 external 来源各有一个 $A_j$；psrwe 合成一个 A。跟作者的 package 走。
3. **没做**：Lu 2022 各层等权合并；psrwe 按每层 current 人数加权。层是按 current 的 PS 分位点切的，各层人数本来就差不多，两种合并差别很小。跟作者的 package 走。
4. **对不上**：Wang 2019 的表 1–2 是部分复现，400 项过了 293 项。没复现的主要是 Scenario I：
   - continuous 不分层时，bias 是原文的 1.5–1.8 倍；
   - 分层后区间偏窄，宽度 0.70，原文是 0.87；coverage 0.84，原文是 0.93。
   
   原文没写模拟用的 PS model，所以查不出对不上的原因。两个 package 对闭式解都对上了，所以不是代码算错。
5. **package 的限制**：只要有一层 external 不到 10 人，`psrwe_powerp` 就拿不到结果。这是 psrwe 自己的问题；engine 在调用前拦下，说明原因，并建议少切几层。每层至少要 1 个 current control；binary 时，如果一层里的 PS 取值超过 10 个，psrwe 用 kernel density 算 overlap，这时要 2 个；continuous 要估每层的 SD，也要 2 个。
6. **和 psrwe 不同的一处**：psrwe 把两组的抽样随机配对再相减，这个配对不受 seed 控制，同样的数据和 seed 跑两次，差值的 SD 会差一点；engine 按链的顺序配对，结果可重复。均值和后验分布一样，SD 只差 Monte Carlo 误差。
7. **psrwe 的做法，照用**：三个量的分层权重不同（对照按每层 current control 人数，治疗按 current treated，差值按全部 current），所以报告的差值不一定正好等于两组相减；结果里有一条说明。
8. **没做**：Studio 里 PS power prior 只能改 A，层数固定用 5；external 太少、5 层切不开时，engine 停下并建议少切几层，要改层数得通过 agent 或 plan（`n_strata`）。PSCL 也是这样。
9. **psrwe 的做法，照用**：每层的初始 prior 用 psrwe 自己的（binary Beta(1, 1)；continuous 时不借的那组，即 treatment，以及 A = 0 时的 control，每层均值 ~ N(0, 1000²)），计划里写的 treatment prior 和 control vague prior 这个方法不用；结果的 prior 说明里写明了。

