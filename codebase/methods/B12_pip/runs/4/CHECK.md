# B12 runs/4：continuous，对作者的闭式解

结论：通过。ψ = 0, 0.01, …, 1 上我们的精确 p 值和作者闭式解最大差 1.07e-14（容差 1e-10）。

- 设定：作者的 `code/authors_supplement/priorconflictcheck.R`：θ0 = 0，informative SD 4，weak SD 400，数据 SD 1，n = 100，样本均值 1.2。
- 闭式解只适用于两个成分中心相同的情形；runs/3 中心不同，只能用精确算法，这里先确认精确算法在闭式解能用的地方是对的。
- 重跑：`Rscript codebase/methods/B12_pip/runs/4/run.R`
