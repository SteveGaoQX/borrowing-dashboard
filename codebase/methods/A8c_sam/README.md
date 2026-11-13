# A8c — SAM prior (self-adapting mixture prior)

Yang, Zhao, Nie, Vallejo & Yuan (2023), *Biometrics* 79(4):2857–2868 (review row A8c, was A9; register id `SAM`).
The control-arm prior is a two-component mixture of an informative prior built from the historical controls (pooled
Beta or a MAP prior) and a vague prior. The mixing weight is not prespecified: it is computed from the current control
data by a likelihood-ratio test of H0: θ = θ̂_h against H1: θ = θ̂_h ± δ, where δ is a clinically significant difference,
w = R/(1+R) with R = L(θ̂_h) / max{L(θ̂_h+δ), L(θ̂_h−δ)} (paper eq. 3; SAMprior computes the reciprocal and w = 1/(1+R')).
The posterior is the conjugate mixture update, so everything is closed form.

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| 1 | **SAMprior** (`SAM_weight`, `SAM_prior`, `get_OC`, `calibrate_cutoff_*`, `post_summary_*`, `PS_prior`) | cran (GitHub source by the first author) | 3.0.0 (CRAN 2026-04-27; loaded 3.0.0) | https://github.com/pengyang0411/SAMprior · https://cran.r-project.org/package=SAMprior | binary (`betaMix`), continuous (`normMix`), exponential survival (`gammaMix`, `likelihood = "exp"`; no OC functions) | `codebase/packages/SAMprior` (commit 903e2e3, 2026-04-27) |
| 2 | Yang et al. 2023 journal supplement `code/code.R` (calls SAMprior 1.0.0: `SAM_weight`, `SAM_prior`, `get_OC` on the ASAS20 MAP example) | journal supplement | written for SAMprior 1.0.0 (2023-08) | https://doi.org/10.1111/biom.13927 (supplementary material) | binary, continuous (examples only) | not saved in `codebase/packages`; local copy `stat_ai/borrowing_review/papers/31_Yang2023_SAM_code_biom13927.zip` |
| 3 | `engine_sam_samprior` (platform adapter: pooled Beta or MAP informative prior → SAMprior → `RBesT::postmix`) | in-house | borrowengines 0.1.0 | `engines/R/15_engine_sam.R` (this repository) | binary | in-house file in `engines/` |

Also seen, not evaluated: the SAM Shiny app at https://trialdesign.org (web tool, no code); CRAN `BDIB` 0.1.1 (published
2026-10-18) implements a self-adapting mixture prior for *longitudinal* data with informative dropout — a different
model, not reviewed.

**We use SAMprior 3.0.0.** It is the authors' own package, it is on CRAN, it is already in the engines renv library
(RBesT 1.12.0 backend, no compilation), and the platform engine `engines/R/15_engine_sam.R` wraps exactly this call chain.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A8c_sam/smoke_test.R      # ~1 s; writes smoke_result.json
```

Historical controls 20/80, current control 13/30, treatment 18/30, δ = 0.15, informative prior Beta(21, 61) (pooled
history on Beta(1,1)), vague Beta(1,1), LRT weight. Result on this Mac (2026-10-19, R 4.5.1, SAMprior 3.0.0, RBesT 1.12.0):
w = 0.1029 (current rate 0.433 vs historical 0.256 is a conflict), equal to the paper's formula to 1e-10; posterior mean of
p_c = 0.4268, equal to the hand-coded conjugate mixture update to 1e-10; P(p_t > p_c) = 0.906. Status **ok**.

## Versions

Loaded SAMprior 3.0.0 = review table = snapshot = engines renv.lock. RBesT loaded 1.12.0; the review table (2026-09) cites
RBesT 1.11-0. Both binaries were built under R 4.5.2 and load in R 4.5.1 with a warning only. The explainer's remark
"本机装的 2.0.0" refers to an older install (MDS-1 time); it no longer applies to this library.

## Jiayue 本轮验证（2026-11-13，待维护者复核）

从仓库根目录、在能加载SAMprior 3.0.0及RBesT 1.12.0的R环境中运行：

```bash
Rscript codebase/methods/A8c_sam/code/jiayue_validation/run_all.R --fresh
```

这条命令重新校准、计算解析OC、每场景模拟2000次、执行独立核对并重建结果。依赖不随交付安装；可用SAM_VALIDATION_LIB指定已有R库。只核对保存结果及哈希可用：

```bash
python3 codebase/methods/A8c_sam/code/jiayue_validation/verify.py
```

|runs编号|内容|本轮结果|
|---|---|---|
|1|Binary LRT权重公式|8/8|
|2|Binary共轭混合后验|32/32|
|3|MDS-1|缺外部固定输入及答案，未运行|
|4|Table 1 Case 1 SAM|8/8场景在3倍论文MCSE内|
|5、6、7|Table 2 三组效应大小 SAM|24/24场景在3倍论文MCSE内|
|8|Continuous平台adapter及原始/汇总数据|11/11|
|9|独立核对与论文/模拟汇总|36/36独立检查；32场景×2000套模拟|

论文Yang et al. 2023，DOI10.1111/biom.13927，权重公式(3)、(5)、(6)。SAMprior 3.0.0的eval_oc函数为解析计算，另做的固定种子模拟及其全部输入分别保存，不能混称。数值差异、容差与PASS见各run/CHECK.md。

正文重建假设：binary历史Beta(121,181)，theta_h用其均值121/302；continuous使用已知sigma=3，历史均值0及N(0,9/n_h)，宽/治疗先验N(0,9)；阈值按正文重新校准5%。未取得作者SI原阈值、历史原始样本或seed，不声称原环境逐位重放。辅助NP/Mix50有8项论文差异，未重跑PP/CP。细节见runs/9/结果说明.md和code/SOURCE.md。

已有MDS-1记录称独立重写核对过16项，本轮因缺stat_ai/master_dataset原资料未重跑；未将该历史记录冒充本轮结果。Survival OC（含Table S4）按Steve 2026-11-10安排暂缓；count不在第一版。PWE、Weibull、AFT扩展未开发。整行仍为partially validated；未改平台登记、共享表或包快照，未在Rockfish运行。
