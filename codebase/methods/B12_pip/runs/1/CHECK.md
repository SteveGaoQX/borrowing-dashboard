# B12 runs/1：binary，无冲突

- 输入：当前对照 13/30，历史对照 20/80，alpha = 0.05，psi 网格步长 0.02；informative 成分 Beta(21, 61)，weak 成分 Beta(1, 1)。
- 期望：精确规则 psi = 0（runs/README 第 1 项；Steve 2026-10-20 的 smoke_result.json）。
- 结果：psi = 0，和期望完全一致（容差 0）。**通过。**
- 参考：WOW 的 Monte Carlo 版本（S = 2000，20 个种子）中位数也是 0，这里没有重跑（要 RBesT）。
- 一条命令：`Rscript codebase/methods/B12_pip/runs/1/run.R`（精确计算，没有随机数）。
