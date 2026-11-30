# B12 runs/8：论文 4.3 节，prostate 数据的线性回归

- 论文：4.3 节正文和 Table 2。作者代码：`code/authors_supplement/4.3 Multiple linear regresssion.R`、`prostate_function.R`。数据是 `lasso2::Prostate`（Stamey et al. 1989，97 个病人）。
- 作者选 ψ 靠模拟（S = 1000），没有设种子，run.R 用 10 个种子各跑一遍。
- 结果：

| 量 | 论文 | 我们 | |
|---|---|---|---|
| LASSO 残差方差 σ̂² | 0.52 | 0.5254（论文应是截断成两位） | ✓ |
| reference / predictive mixture 的 ψ | 0 / 0 | 按论文公式 (6)：10/10 个种子都是 0；ψ = 0 时 P 值 0.24–0.59，远高于 0.05 | ✓ |
| 同上，按作者代码的选择规则 | 0 / 0 | 6/10 个种子是 0，其余 0.1、0.2、0.3、1 | 规则不同，见下 |

- **和论文或作者代码不一样的地方**：
  1. 选 ψ 的规则：论文公式 (6) 是"P ≥ α 的最小 ψ"，作者代码是"P > α 的 ψ 里取 P 最小的那个"。ψ = 0 已经远远通过，按论文规则一定选 0；按代码规则是在 11 个都通过的 P 值里找最小，受模拟噪声影响。和 runs/6 是同一个问题。
  2. predictive mixture 用的也是 reference mixture 算出的 ψ（代码里 `data_mix2` 的 `psi = res_prior_mix$psi`），论文说两者都是 0，一致。
  3. 论文没有报告任何后验数值（只有图 6），所以这里不比后验。
- 环境：`lasso2` 已经从 CRAN 下架，要从存档装（1.2-22）。它的 C 代码用了新版 R 删掉的类型 `Sint`，在 R ≥ 4.x 上要在 `src/lasso.h` 第一行加 `#define Sint int` 才能编译，算法不变：
  ```bash
  curl -LO https://cloud.r-project.org/src/contrib/Archive/lasso2/lasso2_1.2-22.tar.gz
  tar xzf lasso2_1.2-22.tar.gz && sed -i.bak '1i\
  #define Sint int
  ' lasso2/src/lasso.h && R CMD INSTALL lasso2
  ```
- 结论：**通过**（actual.json 的 verdict "reproduced"、pass true）：expected.json 的 3 条标准（σ̂²、两种 mixture 的 ψ 按论文公式都是 0）全部满足；按作者代码的规则 6/10 个种子是 0，记录在 actual.json 的 psi_authors_rule_share_zero，不是标准。
- 一条命令：`Rscript codebase/methods/B12_pip/runs/8/run.R`（约 7 分钟，要 lasso2、mvtnorm）。
