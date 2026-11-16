# code/exact：PIP 的精确 p 值（2026-11-15，Sijia Zhu，借助 Claude 编写）

- `pip_exact.R`
  - `pip_binary_exact()`：binary。先验预测分布是两个 beta-binomial 的混合，p 值 = 先验预测概率不高于观测值那一格的所有结果的总概率（HPD 型），精确求和；在 psi 网格上取第一个 p ≥ alpha 的 psi；再做混合先验的共轭更新，给治疗组时另算 P(p_t > p_c)。
    算法和 `../../smoke_test.R` 里的 `exact_p_binomial` 相同（Steve，2026-10-20），这里加了输入检查、后验和区间。
  - `pip_normal_pvalue()` / `pip_normal_exact()`：正态（sigma 已知）。直接取自 `../../smoke_test.R` 的 `exact_p_normal`，没有改算法。
  - `pip_authors_p_normal()`：作者 `../authors_supplement/priorconflictcheck.R` 里的闭式 p(psi)，只用来核对（runs/4）。
- `check_pip_exact.R`：binary 精确算法的 17 项检查：两个期望值；p 值和不用闭式的数值积分对比（差 < 1e-15）；p(psi) 对 x = 0..30 都随 psi 单调不减；psi = 0 等于 a0 = 1 的固定幂先验、psi = 1 等于不借用；P(p_t > p_c) 和 40 万次 Monte Carlo 在 3 MCSE 内；非法输入会报错。

为什么要这份代码：`../steve_waic_gated/PIP_functions.R`（WOW 论文用的版本，不改）在 binary 上用 Monte Carlo 估 p 值，冲突时选出的 psi 偏小、借得偏多（runs/2：0.16 对 0.24）。

一个注意点：weak 成分是均匀分布 Beta(1, 1) 时，x 接近 n 的几格先验预测概率几乎相等（相对差小到 1e-11）。闭式求和能分清先后；如果改用数值积分或 Monte Carlo，在这几格上可能得到不同的 psi。

还没做：接进平台（engines/R/ 的引擎、methods.yaml 的登记、engines/tests 的测试），按 CONTRIBUTING 3.2 另开 PR。
