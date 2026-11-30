# B12 runs/3：continuous（正态，σ 已知），有冲突

结论：通过。ψ = 0.05，和精确规则的期望值一样（WOW 的 Monte Carlo 中位数也是 0.05）。

- 输入：当前均值 2.0，n = 50，σ = 3；历史 N(0.5, 0.3²)；weak N(0, 100²)；α = 0.05，ψ 步长 0.01。
- 证据：p(0.04) = 0.0433 < 0.05 ≤ p(0.05) = 0.0531。p 值是两正态混合先验预测密度上的 HPD 型 p 值，用求根和混合 CDF 精确算（和 smoke_test.R 的 exact_p_normal 相同，runs/4 核对过）。
- 重跑：`Rscript codebase/methods/B12_pip/runs/3/run.R`
