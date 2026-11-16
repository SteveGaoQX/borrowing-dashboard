# B12 runs/3：continuous（正态，sigma 已知），有冲突

- 输入：当前均值 2.0，n = 50，sigma = 3；历史 N(0.5, 0.3²)；weak N(0, 100²)；alpha = 0.05，psi 网格步长 0.01。
- 期望：精确规则 psi = 0.05（runs/README 第 3 项；smoke_result.json，WOW Monte Carlo 中位数也是 0.05）。
- 结果：psi = 0.05，和期望完全一致（容差 0）。p(0.04) = 0.0433 < 0.05 ≤ p(0.05) = 0.0531。**通过。**
- 算法：两正态混合先验预测密度上的 HPD 型 p 值，用求根加混合 CDF 精确计算，和 smoke_test.R 的 exact_p_normal 相同（见 runs/4 对作者闭式解的核对）。
- 一条命令：`Rscript codebase/methods/B12_pip/runs/3/run.R`。
