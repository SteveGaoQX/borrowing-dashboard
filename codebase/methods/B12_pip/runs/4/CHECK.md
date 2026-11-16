# B12 runs/4：continuous，对作者闭式解

- 设定：作者补充材料 code/authors_supplement/priorconflictcheck.R（Egidi, Pauli & Torelli 2022）：theta0 = 0，informative SD 4，weak SD 400，数据 SD 1，n = 100，样本均值 1.2。
- 比较：psi = 0, 0.01, …, 1 上，我们的精确 p 值（pip_normal_pvalue）和作者的闭式 p(psi)。
- 结果：最大差 1.07e-14，容差 1e-10。**通过。**（smoke_result.json 记的是 1.1e-14。）
- 意义：作者的闭式解只适用于两个成分中心相同的情形；runs/3 的两个成分中心不同，只能用我们的精确算法，这里先在闭式解能用的情形下确认它是对的。
- 一条命令：`Rscript codebase/methods/B12_pip/runs/4/run.R`。
