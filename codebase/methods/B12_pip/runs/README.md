# B12 runs

四部分，都可以一条命令重跑（2026-11-15，Sijia；runs/9、runs/10 2026-11-27 加）。

## 1–4：精确算法的核对（smoke test 的四项）

代码在 `../code/exact/pip_exact.R`，都是精确计算，没有随机数。2026-11-27 按 Steve 复核 PR 3 的意见改了 p 值函数（见 runs/10）以后重跑，四项结果不变（只有 runs/1 一个 p 值在第 13 位有效数字上差 1e-13）。

| run | 内容 | 期望 | 结果 |
|---|---|---|---|
| 1 | binary，无冲突：x = 13，n = 30，x_h = 20，n_h = 80，alpha 0.05 | psi 0 | 0，通过 |
| 2 | binary，有冲突：x = 24 | psi 0.24（WOW Monte Carlo 中位数 0.16） | 0.24，通过 |
| 3 | 正态，有冲突：ybar 2.0，n 50，sigma 3，历史 N(0.5, 0.3²)，weak N(0, 100²) | psi 0.05 | 0.05，通过 |
| 4 | 作者闭式解（priorconflictcheck.R 的设定） | p(psi) 曲线一致 | 最大差 1.07e-14，通过 |

## 5–8：复现论文（Egidi, Pauli & Torelli 2022, Can J Stat）里的数字

用的是作者补充材料里的代码（`../code/authors_supplement/`，没有改）。作者的代码都没有设种子，所以凡是靠模拟的数字，run.R 都换多个种子跑，看论文的数字是否落在范围里。

每个 actual.json 的 verdict 和 pass 把 expected.json 里的每一条标准都算进去（checks：标准、论文值、我们的值、是否通过、差多少）。

| run | 论文 | 结论 | 复现了 | 没过的标准（差多少） |
|---|---|---|---|---|
| 5 | 3.8 节，正态例子 | 通过，6/6 | ψ = 0.25、P 值 0.01、ψ 处的 P 值 0.25、predictive prior 的 ψ = 0 和 P = 1；无冲突时的 0.985 相容（论文没给样本均值） | 无。另外：正文的 "c = 100" 实际对应代码的 SD 400，不是 SD 40 |
| 6 | 4.2 节，bioassay | **部分复现，2/6** | T = 3.24；weak 先验的 P 值 0.021 在 10 个种子的范围 0.011–0.029 内 | informative 先验的 P 值 0.023 比种子范围 [0.0239, 0.0374] 低 0.0009；**ψ = 0.5 / 0.3 复现不出**：作者算法在 20 个种子上选中 0/20、2/20 次（P 值在直方图计数上算，有下标错位；选择规则和论文公式不同）；Evans & Jang 的 0.1073 没有核对；另附精确计算 |
| 7 | 4.1 节，logistic 分离 | **部分复现，6/11** | T = 0、informative 先验 SD 0.33、mixture 后验中位数 −3.5、weakly informative −5.5（按论文写的不缩放先验）及对应比值比 | informative 后验中位数 0.5 比 30 个种子的范围 [−0.217, 0.414] 高 0.086；作者代码的默认先验（rstanarm 自动缩放）下 weak 中位数 −5.5 比范围 [−8.597, −6.025] 高 0.525；两者的比值比同样没过；作者函数选出 ψ = 0 只有 9/30 |
| 8 | 4.3 节，prostate | 通过，3/3 | σ̂² = 0.52；按论文公式两种 mixture 的 ψ = 0（10/10） | 无。按作者代码的选择规则只有 6/10 是 0（不是标准） |

每个文件夹的 CHECK.md 写了逐项的数字、容差和原因。

## 9：平台 OC 网格上的操作特性（2026-11-27，Sijia）

| run | 内容 | 期望 | 结果 |
|---|---|---|---|
| 9 | grid_v1 的 40 个 binary 场景（`scripts/make_oc_grid.py`），每个 1000 次重复，同一批种子；跑 NO_BORROW、FULL_POOL 和 PIP（alpha 0.05，psi_step 0.02） | 两个对照和 grid_v1 完全一致；PIP 的拒绝率在两个对照之间（2 个 MC SE） | 两个对照差 0；40/40 在两者之间，通过。发现：默认设置下 PIP 对历史偏移反应很弱，历史对照偏差 −0.10 时一类错误 0.275 / 0.330，是除完全合并外最高的，见 `9/CHECK.md` |

## 10：冲突 p 值的精确核对（2026-11-27，Sijia）

| run | 内容 | 期望 | 结果 |
|---|---|---|---|
| 10 | Steve 复核 PR 3 后的核对：binary p 值对精确分数运算（77,875 个情形，n 1–300，五种弱成分）；选出的 ψ；p(ψ) 的单调性；Steve 的四个例子；引擎对 MDS-1 参考答案（75 个重复） | 引擎、pip_exact.R、smoke_test.R 全部等于精确值；Steve 的例子给出 ψ = 1、0.52（binary）、1（continuous） | 14 项检查全部通过。1.0 在 7,385 个情形里错（全部偏大），1.1 一个不错。另一个发现：弱成分不是 Beta(1, 1) 时、以及 continuous 时，p(ψ) 不一定随 ψ 单调，见 `10/CHECK.md` |

## 重跑

```bash
for k in 1 2 3 4 5; do Rscript codebase/methods/B12_pip/runs/$k/run.R; done      # 几秒
Rscript codebase/methods/B12_pip/code/exact/check_pip_exact.R                       # binary 精确算法的 17 项检查
Rscript codebase/methods/B12_pip/runs/6/run.R    # 约 1 分钟，要 rstanarm
Rscript codebase/methods/B12_pip/runs/7/run.R    # 约 8 分钟，要 rstan、rstanarm、arm（编译一个 Stan 模型）
Rscript codebase/methods/B12_pip/runs/8/run.R    # 约 7 分钟，要 lasso2（CRAN 存档，安装方法见 8/CHECK.md）、mvtnorm
cd codebase/methods/B12_pip/runs/9 && python3 compare.py   # 用存好的结果；重跑模拟见 9/CHECK.md（约 40 分钟）
python3 codebase/methods/B12_pip/runs/10/gen_exact.py && Rscript codebase/methods/B12_pip/runs/10/run.R   # 约 30 秒 + 1 分钟
```

5–8 在 R 4.3.3、rstan 2.32.5、rstanarm 2.32.1 上跑过；Steve 的 Mac 按仓库的规矩不编译 Stan，runs/7 要在 Rockfish 或装了 Stan 工具链的电脑上跑。
