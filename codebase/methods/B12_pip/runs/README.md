# B12 runs

四个都已存成可重跑的文件夹（2026-11-15，Sijia），代码在 `../code/exact/pip_exact.R`，都是精确计算，没有随机数。

| run | 内容 | 期望 | 结果 |
|---|---|---|---|
| 1 | binary，无冲突：x = 13，n = 30，x_h = 20，n_h = 80，alpha 0.05 | psi 0 | 0，通过 |
| 2 | binary，有冲突：x = 24 | psi 0.24（WOW Monte Carlo 中位数 0.16） | 0.24，通过 |
| 3 | 正态，有冲突：ybar 2.0，n 50，sigma 3，历史 N(0.5, 0.3²)，weak N(0, 100²) | psi 0.05 | 0.05，通过 |
| 4 | 作者闭式解（priorconflictcheck.R 的设定：theta0 0，SD 4 / 400，数据 SD 1，n 100，sbar 1.2） | p(psi) 曲线一致 | 最大差 1.07e-14，通过 |

全部重跑：

```bash
for k in 1 2 3 4; do Rscript codebase/methods/B12_pip/runs/$k/run.R; done
Rscript codebase/methods/B12_pip/code/exact/check_pip_exact.R     # binary 精确算法的 17 项检查
```
