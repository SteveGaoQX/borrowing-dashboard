# B12 runs/2：binary，有冲突

- 输入：当前对照 24/30，历史对照 20/80，alpha = 0.05，psi 网格步长 0.02；informative 成分 Beta(21, 61)，weak 成分 Beta(1, 1)。
- 期望：精确规则 psi = 0.24（runs/README 第 2 项；Steve 2026-10-20 的 smoke_result.json）。
- 结果：psi = 0.24，和期望完全一致（容差 0）。p(0.22) = 0.0497 < 0.05 ≤ p(0.24) = 0.0542。**通过。**
- 对照组后验：weak 成分的后验权重 1.000，均值 0.781，SD 0.072，95% 等尾区间 [0.625, 0.904]。
- 发现（不是失败）：WOW 的 Monte Carlo 版本（S = 2000，20 个种子）中位数是 0.16，比规则本意借得多，这是换成精确算法的原因。
- 注意：weak 成分换成 Beta(0.5, 0.5) 时这个例子会得到 0.28，所以两个先验成分都写在 params.json 里。
- 一条命令：`Rscript codebase/methods/B12_pip/runs/2/run.R`。
