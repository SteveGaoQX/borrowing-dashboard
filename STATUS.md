# 方法状态表

每个方法一行。✅ = 做好了，Studio 里能选；**在做** = 有人在做，别人先不要动；不做 = 这一版不做；— = 原文没有这个 endpoint。

开始新工作前先看置顶的 [issue 101](https://github.com/SteveGaoQX/borrowing-dashboard/issues/101)。每个方法的做法和默认值在 main 的 `src/dynborrow/register/methods.yaml`。

| 方法 | Binary | Continuous | Survival |
|---|---|---|---|
| No borrowing、Full pooling | ✅ | ✅ | ✅ |
| Fixed power prior | ✅ | ✅ | ✅ |
| Normalized power prior | ✅ | ✅ | ✅ |
| EB power prior | 不做 | ✅ | 不做 |
| Calibrated power prior | **在做**（Jiayue，issue 64；做哪些 endpoint 由 Jiayue 定） | | |
| PDCCPP power prior | 不做 | 不做 | 不做 |
| Commensurate prior | ✅ | ✅ | ✅ |
| Robust MAP | ✅ | ✅ | — |
| EB-rMAP | ✅ | ✅ | 不做 |
| EXNEX | 不做 | 不做 | ✅ |
| SAM prior | ✅ | ✅ | ✅ |
| Discount prior | ✅ | ✅ | ✅ |
| Elastic prior | ✅ | ✅ | ✅ |
| Test-then-pool | ✅ | ✅ | — |
| LEAP | ✅ | ✅ | 不做 |
| PIP mixture prior | **在做**（Sijia，PR 3） | **在做**（Sijia，PR 3） | 不做 |
| PSCL | ✅ | ✅ | 不做 |
| PS power prior | ✅ | ✅ | 不做 |
| PS-SAM | ✅ | ✅ | 不做 |
| PS-stratified Kaplan–Meier | — | — | ✅ |
| PS commensurate | ✅ | 不做 | ✅ |
| srEC（selective borrowing） | 不做 | ✅ | ✅ |
| Case-weighted power prior | 不做 | ✅ | ✅ |
| Tan two-step | — | — | ✅ |
| MEM、MEM + BART、model averaging | 不做 | 不做 | 不做 |
| Adjusted regression | 只作 benchmark 的参照，Studio 里选不到 | | |

暂停、先不要再改的 PR 和 issue：PR 24、25、26、27、32、38、40；issue 17、18、19。
