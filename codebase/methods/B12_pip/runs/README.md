# B12 runs

两部分，都可以一条命令重跑（2026-11-15，Sijia）。

## 1–4：精确算法的核对（smoke test 的四项）

代码在 `../code/exact/pip_exact.R`，都是精确计算，没有随机数。

| run | 内容 | 期望 | 结果 |
|---|---|---|---|
| 1 | binary，无冲突：x = 13，n = 30，x_h = 20，n_h = 80，alpha 0.05 | psi 0 | 0，通过 |
| 2 | binary，有冲突：x = 24 | psi 0.24（WOW Monte Carlo 中位数 0.16） | 0.24，通过 |
| 3 | 正态，有冲突：ybar 2.0，n 50，sigma 3，历史 N(0.5, 0.3²)，weak N(0, 100²) | psi 0.05 | 0.05，通过 |
| 4 | 作者闭式解（priorconflictcheck.R 的设定） | p(psi) 曲线一致 | 最大差 1.07e-14，通过 |

## 5–8：复现论文（Egidi, Pauli & Torelli 2022, Can J Stat）里的数字

用的是作者补充材料里的代码（`../code/authors_supplement/`，没有改）。作者的代码都没有设种子，所以凡是靠模拟的数字，run.R 都换多个种子跑，看论文的数字是否落在范围里。

| run | 论文 | 复现了 | 没复现 / 有出入 |
|---|---|---|---|
| 5 | 3.8 节，正态例子 | ψ = 0.25、P 值 0.01、predictive prior 的 ψ = 0 | 正文的 "c = 100" 实际对应代码的 SD 400，不是 SD 40 |
| 6 | 4.2 节，bioassay | T = 3.24；weak 先验的 P 值 0.021 在 10 个种子的范围 0.011–0.029 内 | **ψ = 0.5 / 0.3 复现不出**：作者算法在 20 个种子上给出 0.2–1.0 / 0–0.9（P 值在直方图计数上算，有下标错位；选择规则和论文公式不同）；另附精确计算 |
| 7 | 4.1 节，logistic 分离 | T = 0、informative 先验 SD 0.33、mixture 后验中位数 −3.5、weakly informative −5.5（按论文写的不缩放先验） | informative 后验中位数 0.5 略高于 30 个种子的范围（最大 0.41）；新版 rstanarm 默认先验会自动缩放 |
| 8 | 4.3 节，prostate | σ̂² = 0.52；按论文公式 ψ = 0（10/10） | 按作者代码的选择规则只有 6/10 是 0 |

每个文件夹的 CHECK.md 写了逐项的数字、容差和原因。

## 重跑

```bash
for k in 1 2 3 4 5; do Rscript codebase/methods/B12_pip/runs/$k/run.R; done      # 几秒
Rscript codebase/methods/B12_pip/code/exact/check_pip_exact.R                       # binary 精确算法的 17 项检查
Rscript codebase/methods/B12_pip/runs/6/run.R    # 约 1 分钟，要 rstanarm
Rscript codebase/methods/B12_pip/runs/7/run.R    # 约 8 分钟，要 rstan、rstanarm、arm（编译一个 Stan 模型）
Rscript codebase/methods/B12_pip/runs/8/run.R    # 约 7 分钟，要 lasso2（CRAN 存档，安装方法见 8/CHECK.md）、mvtnorm
```

5–8 在 R 4.3.3、rstan 2.32.5、rstanarm 2.32.1 上跑过；Steve 的 Mac 按仓库的规矩不编译 Stan，runs/7 要在 Rockfish 或装了 Stan 工具链的电脑上跑。
