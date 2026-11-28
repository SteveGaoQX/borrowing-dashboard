# code/exact：PIP 的精确 p 值（2026-11-15，Sijia Zhu，借助 Claude 编写）

- `pip_exact.R`
  - `pip_binary_exact()`：binary。先验预测分布是两个 beta-binomial 的混合，p 值 = 先验预测概率不高于观测值那一格的所有结果的总概率（HPD 型），精确求和；在 psi 网格上取第一个 p ≥ alpha 的 psi；再做混合先验的共轭更新，给治疗组时另算 P(p_t > p_c)。
    算法和 `../../smoke_test.R` 里的 `exact_p_binomial` 相同（Steve，2026-10-20），这里加了输入检查、后验和区间。
    **2026-11-27 改过**（Steve 复核 PR 3 时发现）：原来直接比较混合概率 m(k) ≤ m(x)·(1 + 1e-12)，冲突大时信息成分那一项 (1 − psi)·I(k) 和 psi·W(k) 相比小到在双精度里被吞掉，比观测值更可能的结果被当成并列，p 值偏大、psi 偏小、借得偏多（当前 100/100 对历史 20/80：psi 0.28，应为 1）。现在在 W(k) = W(x) 的地方直接比较 log I，其余地方比较两项差的符号。和精确的分数运算比，77,875 个情形全对（`../../runs/10`）；旧版错 7,385 个，全部偏大。和引擎 `engines/R/29_engine_pip.R` 是同一个函数。后验权重也改成在对数尺度上算。
  - `pip_normal_pvalue()` / `pip_normal_exact()`：正态（sigma 已知）。直接取自 `../../smoke_test.R` 的 `exact_p_normal`，没有改算法。2026-11-27 加了一行：观测均值处的混合密度下溢成 0 时返回 p = 0（原来返回 1，结果变成完全合并）。
  - `pip_authors_p_normal()`：作者 `../authors_supplement/priorconflictcheck.R` 里的闭式 p(psi)，只用来核对（runs/4）。
- `check_pip_exact.R`：binary 精确算法的 23 项检查：两个期望值；p 值和不用闭式的数值积分对比（最大差 1.0e-15）；冲突大的 4 个情形和精确分数运算对比（相对差 < 1e-10）及对应的 psi（1 和 0.52）；p(psi) 对 x = 0..30 都随 psi 单调不减（weak Beta(1, 1)）；psi = 0 等于 a0 = 1 的固定幂先验、psi = 1 等于不借用；P(p_t > p_c) 和 40 万次 Monte Carlo 在 3 MCSE 内；非法输入会报错。

为什么要这份代码：`../steve_waic_gated/PIP_functions.R`（WOW 论文用的版本，不改）在 binary 上用 Monte Carlo 估 p 值，冲突时选出的 psi 偏小、借得偏多（runs/2：0.16 对 0.24）。

一个注意点：weak 成分是均匀分布 Beta(1, 1) 时，x 接近 n 的几格先验预测概率几乎相等，因为 W(k) = 1/(n + 1) 对所有 k 都一样，差别只在很小的 I(k) 上。所以不能直接比较混合概率（2026-11-27 前的版本就错在这里），要比较 I(k) 本身；数值积分或 Monte Carlo 在这几格上也分不清先后。

已接进平台（2026-11-16）：`engines/R/29_engine_pip.R`、methods.yaml 的 PIP（2026-11-27 起 1.1）、`engines/tests/testthat/test-pip.R`。
