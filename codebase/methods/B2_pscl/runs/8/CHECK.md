# B2 runs/8：PR #14 的两个决定

1. inverse_distance 去掉，只留 distance。
2. cjk 不开放，只用 jk。

actual.json：20 条过了 11 条（pass false）。没过的 9 条就是下面两个问题。

## inverse_distance

psrwe 里外部对照少于 10 个的层，r_s 设为 0（"External data ignored"）。分配份额：

- distance：r_s / Σ r，这些层是 0
- inverse_distance：(1 − r_s)⁻¹ / Σ (1 − r)⁻¹，r_s = 0 时这一项是 1，照样分到借用

然后 N_Borrow_s = min(n0_s, A · share_s)，Alpha_s = N_Borrow_s / n0_s。所以 inverse_distance 有两个问题，算 psrwe 的 bug：

- 被忽略的层还在借。10 层、A = 40 时 4 个数据集都有：imbalanced 里只有 4–8 个外部对照的层 alpha 到 0.45，这些层一共借了 balanced 1.1、imbalanced 3.6、drift_neg 6.5、poor_overlap 3.3 个（`invdist.csv`）。
- 空层分走份额又被 n0 = 0 封顶，借用量直接丢了：poor_overlap 只借到 40 里的 14.4（distance 是 34），空层 Alpha = 0/0。runs/7 里 1000 次有 348–367 次 SE 是 NaN。

把这些层设成 0 能修，但修完和 distance 基本一样：runs/7 和 oc_demo_pscl 里两者的 type I / power 最多差 0.007。所以直接去掉。

## cjk

imbalanced binary，效应 0 和 0.7，各 1000 次，5 层，distance。jk 和 cjk 用同一批数据，点估计相同，只比 SE（`cjk_summary.csv`）。

| 格子 | A | SE/SD jk | SE/SD cjk | 覆盖率 jk | 覆盖率 cjk | type I / power jk | type I / power cjk |
|---|---|---|---|---|---|---|---|
| null | 0 | 0.95 | 1.37 | 0.923 | 0.979 | 0.039 | 0.011 |
| null | 50 | 1.01 | 1.56 | 0.944 | 0.993 | 0.025 | 0.004 |
| alt | 0 | 0.98 | 1.42 | 0.942 | 0.989 | 0.479 | 0.228 |
| alt | 50 | 1.01 | 1.54 | 0.956 | 0.993 | 0.673 | 0.370 |

覆盖率范围 [0.936, 0.964]（2 MC SE）。cjk 四格都偏高，SE 大了 37–56%，power 几乎减半，每次拟合还要 8.6 秒。jk 只有 null、A = 0 偏低（0.923），这格没借用。

实际 SD 里已经包含每次重新估 PS 和分层的变异，jk 和它对得上。cjk 偏大可能是留一后分位点移动、很多人换层，jackknife 对这种不平滑的估计会高估，没单独验证。alt 里 rep 2 和 657 的 cjk SE 是 NA。

## Rerun

```
PYTHONPATH=../../../../../src python3 gen.py    # cells/*.reps.csv，不入库
bash -l cannon_setup.sh                         # Cannon，R 4.5.1，psrwe 3.2-2；这次是 test 分区 40 核一个作业（65624465）
Rscript invdist.R                               # Cannon，R 4.5.1
python3 summarise_cjk.py                        # cjk_summary.csv、actual.json
```
