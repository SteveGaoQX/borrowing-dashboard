# B12 runs/1：binary，无冲突

结论：通过。ψ = 0，和精确规则的期望值一样。

- 输入：当前对照 13/30，历史 20/80，α = 0.05，ψ 步长 0.02；informative Beta(21, 61)，weak Beta(1, 1)。
- 期望：ψ = 0（Steve 2026-10-20 的 smoke_result.json），容差 0。
- WOW 的 Monte Carlo 版本（S = 2000，20 个种子）中位数也是 0，没有在这里重跑（要 RBesT）。
- 重跑：`Rscript codebase/methods/B12_pip/runs/1/run.R`（精确计算，没有随机数）
