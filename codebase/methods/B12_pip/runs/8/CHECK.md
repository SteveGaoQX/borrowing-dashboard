# B12 runs/8：论文 4.3 节，prostate 数据的线性回归

结论：通过，3/3 条标准。σ̂² = 0.5254（论文 0.52）；按论文公式 (6)，两种 mixture 的 ψ 在 10/10 个种子都是 0。

- 作者代码 `prostate_function.R`，数据 `lasso2::Prostate`（97 人）。作者选 ψ 靠模拟（S = 1000）没设种子，用 10 个种子。
- ψ = 0 时 P 值 0.24–0.59，远高于 0.05，所以公式 (6) 一定选 0。作者代码的规则（"通过的 ψ 里取 P 最小的"）只有 6/10 是 0，其余 0.1、0.2、0.3、1，这不是标准，记在 `psi_authors_rule_share_zero`。
- 作者代码里 predictive mixture 直接用 reference mixture 的 ψ（`psi = res_prior_mix$psi`）。
- 论文没报后验数值（只有图 6），所以不比后验。
- lasso2 已从 CRAN 下架，要装存档 1.2-22，并在 `src/lasso.h` 第一行加 `#define Sint int`：
  ```bash
  curl -LO https://cloud.r-project.org/src/contrib/Archive/lasso2/lasso2_1.2-22.tar.gz
  tar xzf lasso2_1.2-22.tar.gz && sed -i.bak '1i\
  #define Sint int
  ' lasso2/src/lasso.h && R CMD INSTALL lasso2
  ```
- 重跑：`Rscript codebase/methods/B12_pip/runs/8/run.R`（约 7 分钟）
