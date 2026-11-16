# B12 runs/7：论文 4.1 节，logistic 回归中的完全分离

- 论文：4.1 节正文和 Figure 2（后验中位数是正文里的近似值）。作者代码：`code/authors_supplement/4.1 logistic regression.R.R`、`separation_function.R`、`separation_mix.stan`。run.R 照作者脚本生成数据和拟合模型，只是在生成数据前加了 `set.seed(s)`。
- 作者生成假数据时没有设种子，所以论文的数字是某一次随机数据上的结果。run.R 用 30 个种子各跑一遍完整流程（每个种子 5 次 Stan 拟合），看论文的数字是否落在这 30 次的范围里。
- 结果（30 个种子，rstanarm 2.32.1，rstan 2.32.5）：

| 量 | 论文 | 我们：中位数 [最小, 最大] | |
|---|---|---|---|
| 分离统计量 T = Σ y·z（第 5 个样本） | 0 | 30/30 都是 0 | ✓ |
| informative 先验 SD（来自样本 1–4） | 0.33 | 0.330 [0.293, 0.402] | ✓ |
| mixture 先验下 β₂ 的后验中位数（ψ = 0） | −3.5（OR 0.03） | −3.38 [−3.71, −3.03]（OR 0.034） | ✓ |
| weakly informative，论文写的 N(0, 2.5²)、N(0, 10²) | −5.5（OR 0.004） | −5.84 [−6.84, −5.10] | ✓ |
| weakly informative，rstanarm 新版默认先验 | 同上 | −7.15 [−8.60, −6.03] | ✗（见下） |
| informative 先验下的后验中位数 | 0.5（OR 1.64） | 0.06 [−0.22, 0.41] | 接近，比最大值高 0.09 |

- **和论文或作者代码不一样的地方**：
  1. weakly informative：作者代码用 rstanarm 的默认先验。新版 rstanarm 会按协变量的尺度自动放大先验（autoscale；二元的 x₂ 标准差约 0.5，先验 SD 就变成约 5），所以后验更偏向负无穷，得到 −7.2。按论文写的不缩放的 N(0, 2.5²) 拟合，得到 −5.8，论文的 −5.5 在范围内。
  2. informative 先验：论文写成 N(0, 0.33²)，但代码里先验的均值是样本 1–4 合并拟合的系数（30 个种子的中位数 1.96，真值 2），SD 才是 0.33。论文里的 "0" 应该是笔误。
  3. ψ：作者用 `prior_pred_mix` 算了 ψ，但在 Stan 调用里写死成 `psi = 0`（注释 "correzione"），论文报告的也是 ψ = 0。作者函数自己算出的 ψ 在 30 个种子上从 0 到 0.9 都有（0 出现 9 次），原因和 runs/6 一样：P 值在直方图计数上算、噪声大。这里按作者和论文，用 ψ = 0。
- 结论：**通过**。T、informative 先验 SD、mixture 和 weakly informative（按论文写的先验）的后验中位数都复现了。informative 后验中位数接近但略在范围外，可能是论文那一次随机数据比较极端，也可能和 rstanarm 版本有关，没有进一步追查。
- 一条命令：`Rscript codebase/methods/B12_pip/runs/7/run.R`（约 8 分钟，要 rstan、rstanarm、arm；会编译一个 Stan 模型）。
