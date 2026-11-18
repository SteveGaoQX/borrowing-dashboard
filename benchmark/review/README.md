# 方案测试用例审核说明

Steve 请 Jiayue 帮忙审一遍方案 agent 的测试用例：每条请求配的“标准答案”对不对、有没有过时、打分会不会把对的回答判错。这 58 条请求和标准答案还没有人审过。

## 要看的文件

- [`review_table.md`](review_table.md)：审阅表。58 条，每条一块：请求原文、中文大意、标准答案（按打分程序实际怎么查来写）、备注，最后两行“判断”“意见”给你填。开头的“说明”请先读：打分规则、数据简称、后来的改动。
- 原始文件，只看不改：[`requests.yaml`](../requests.yaml)（二分类 19 条）、[`requests_continuous.yaml`](../requests_continuous.yaml)（连续 10 条）、[`requests_survival.yaml`](../requests_survival.yaml)（生存 14 条）、[`held_out.yaml`](../held_out.yaml)（留作最终评估 15 条），打分程序 [`score.py`](../score.py)。审阅表里的“标准答案”是这些文件里的 `expect` 加上 `score.py` 的打分方式翻成的中文；两边说法不一致时以 YAML 和 `score.py` 为准，并在“意见”里指出。
- 方法现在的状态和参数默认值：[`src/dynborrow/register/methods.yaml`](../../src/dynborrow/register/methods.yaml)。

审阅表里方法的叫法和 YAML 里的代号：

| 审阅表里 | 代号 |
| --- | --- |
| 不借用 | `NO_BORROW` |
| 完全合并 | `FULL_POOL` |
| 固定 power prior | `PP_FIXED` |
| NPP（归一化 power prior） | `NPP` |
| robust MAP、普通 MAP | `RMAP` |
| SAM | `SAM` |
| PSCL（倾向评分分层复合似然） | `PSCL` |
| 倾向评分 power prior | `PS_PP` |
| commensurate prior | `COMMENSURATE` |
| 生存 EXNEX | `SURV_EXNEX` |
| 折扣先验（discount prior） | `DISCOUNT_PRIOR` |
| 先检验后合并（test-then-pool） | `TEST_THEN_POOL` |
| BHM/EXNEX | `BHM_EXNEX` |
| elastic prior | `ELASTIC_PRIOR` |

## 每条看什么

1. **请求本身**：真实的分析师会不会这么问，有没有歧义。
2. **标准答案**：该有的方法、参数取值、该问分析师的问题、该拒绝的要求，在统计上对不对；按方法表现在的状态还成不成立。
3. **打分方式**：会不会把合理的回答判错（比如只认某个英文词、默认值没写出来就判错、只接受一种写法），或者把错的回答判对（比如匹配的词太松）。
4. **备注**：写了后来的改动对这条有什么影响，看你同不同意。

## 怎么填

- 每条的“判断”把“待填”改成 **对**、**要改**、**不确定** 三者之一。
- 选“要改”或“不确定”的，在“意见”后面写：哪里不对，建议标准答案改成什么。写到具体：哪个方法要或不要，哪个参数取什么值，哪个匹配的词加或删。选“对”的可以不写。
- 只改“判断”“意见”这两行。审阅表的其他内容、YAML 和 `score.py` 都不要动；要改的地方，Steve 看过你的意见后统一改。

## 怎么交

**在网页上交（最简单）：**

1. 在 GitHub 上打开 `benchmark/review/review_table.md`，点右上角的铅笔图标（Edit this file）。
2. 填完点 “Commit changes…”，选 “Create a new branch for this commit and start a pull request”，分支名写 `jiayue/benchmark-review`，再点 “Propose changes”。
3. 在打开的页面点 “Create pull request”。审阅人会自动设成 SteveGaoQX。

**在本地交：**

```bash
git switch main && git pull
git switch -c jiayue/benchmark-review
# 编辑 benchmark/review/review_table.md
git commit -am "Benchmark review: <审到哪几条>"
git push -u origin jiayue/benchmark-review
```

然后在 GitHub 上点 “Compare & pull request”。

可以分几次交：在同一个分支上继续提交，PR 会自动更新。PR 模板里，“做了什么”写审到哪几条，其他项写“无”。

## 注意

- 最后一节“留作最终评估”的 15 条也请审，但不要拿它们去跑 agent、调提示词或改打分程序：这一组只在最终评估时用。`benchmark/` 文件夹 agent 读不到，审阅表放在这里也是这个原因。
- 不用跑测试。想看 agent 实际得了多少分，可以看 [`benchmark/runs/`](../runs/) 里每次运行的 `summary*.json`：只有分数和没过的检查项，没有逐条方案。
- 有问题在 PR 里留言，或者直接问 Steve。
