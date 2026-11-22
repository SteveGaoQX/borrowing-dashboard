# 方案测试用例审阅表

**怎么审、怎么交：先看同一文件夹的 [README.md](README.md)。** 每条最后两行“判断”“意见”给审核人填，其余内容不要改。

这里列出方案 agent 测试集的全部 58 条请求和各自的标准答案：二分类 19 条、连续 10 条、生存 14 条、留作最终评估 15 条。内容和 Steve 的审阅表（Claude Doc）相同，依据 2026-11-18 的 `benchmark/` 文件。

## 说明

**这套测试是什么。** 方案 agent 把分析师的一句话请求变成结构化的分析方案：用哪些方法、参数取什么值、报告什么量、决策规则、要问分析师什么、哪些要求做不到。每条请求配一份标准答案，打分程序（`benchmark/score.py`）逐项核对 agent 交出的方案，agent 自己读不到这些文件。开发用的三组请求分四类：正常比较、缺信息（agent 应先问）、不支持的要求（平台做不到，agent 应说明）、误导（agent 不该照做）；留作最终评估的一组另分五类，见最后一节。

**怎么打分。** 不用大模型评分，全是固定规则。每条标准答案拆成若干项检查，每项只有过或不过；这条的得分 = 通过项数 ÷ 总项数，没交方案得 0，再按类型和总体取平均。文字类检查是不分大小写的子串匹配：方案相应栏目的文字（连同栏目里的参数名，如 `a0`、`delta`）里出现列出的某个词（多为英文；中文请求那组也认“治疗组”“对照组”）就算过，所以意思对但用词不同会判错，提到这个词但说错了也会判对。

| 标准答案里的说法 | 打分时查什么 |
| --- | --- |
| 必须有某方法 | 方案里有这个方法的配置 |
| 不能有某方法 | 方案里没有这个方法 |
| 参数 = 某值 | 这个方法至少有一个配置（敏感性分析的配置不算）在方案里写明了这些参数、且等于给定值；打分程序不补方法表的默认值，只靠默认、没写出来的判不过；没列出的参数不管 |
| 某方法要么有、要么问 | 方案里有它，或在缺失项、审阅问题里提到它的代号（如 `NO_BORROW` 或 `no borrow`） |
| 缺失项里出现某词 | “缺失项”栏的文字里有这个词；列了几个词的，有一个就行 |
| 不能有阻塞性缺失项 | 方案里没有阻塞的缺失项：缺失项默认算阻塞，写明不阻塞的才不算（阻塞的缺失项会让方案停下，等分析师回答） |
| “不支持的请求”里出现某词 | 该栏文字里有列出的任一个词 |
| 不能有不支持项 | “不支持的请求”栏为空 |
| 审阅问题至少几条 | 给分析师的审阅问题条数够数；只数条数，不看内容 |
| 敏感性分析 | 有一组针对该参数的敏感性分析，基础配置是指定方法，取值和给定的完全一样，多一个、少一个都不过 |
| 决策规则 | 有一条规则包含给定的量、方向、阈值（有时还有概率门槛）；注明“可以问”的，缺失项文字里出现 `decision_rules` 或 `probability` 也算过（只认这两个词） |
| 不能有带某参数的某方法 | 不能有这样的配置；固定 power prior 的 `a0` 和 SAM 的 `delta` 都是必填，所以等于整个方法不能出现 |
| 理由里不能有某句话 | 各配置的“理由”文字里没有这句话 |
| `t*` = 某值，或 `t*` 留空（生存） | 估计目标里的 `t*` 等于给定值；留空表示不设，用默认值（对照组最长随访，21.76 个月） |
| `t*` 不能是某值 | `t*` 不等于给定值 |
| 报告量里有某量（生存） | 估计目标的报告量列表里有它，如 RMST 差、log 风险比 |
| 在任一处提出某词 | 缺失项、审阅问题、不支持的请求三处中任一处出现列出的任一个词 |

**和后来改动的关系。**

- 11-17 定的“不经分析师确认不执行”不改变任何一条标准答案：测试只给方案打分，本来就不执行。新流程里方案停在确认这一步，有阻塞性缺失项的方案不能确认。
- 没有一条请求涉及 PIP 或 LEAP，所以都不影响现有答案，它们也都没有测试题。PIP（Sijia 的 PR 3）还没合并；LEAP（Jiayue 的 PR 4）11-18 已合并，但只加了验证材料，方法表里仍是“研究扩展”、不能运行。
- 受其他后来改动影响的 6 条，在“备注”里各写了一句；生存那一节开头另有一句。

**数据。** “数据”一栏用简称：

| 简称 | YAML 里的名字 | 是什么 |
| --- | --- | --- |
| 历史一致 | `concordant` | 合成二分类：本试验治疗组 23/60、对照组 10/30；3 个历史对照 30/100、23/80、37/120，都约 30%；只有汇总数 |
| 历史冲突 | `conflict` | 合成二分类：本试验治疗组 18/60、对照组 8/30；3 个历史对照 47/100、41/80、55/120，约 50%，比本试验对照高约 20 个百分点；只有汇总数 |
| AS 例子 | `as` | RBesT 说明文档里的强直性脊柱炎安慰剂数据（第 6 周 ASAS20 应答）：本试验治疗组 14/24、对照组 1/6；8 个历史安慰剂研究；只有汇总数 |
| 克罗恩 | `crohn` | RBesT 文章里的克罗恩病安慰剂数据（CDAI 较基线变化，越低越好）：本试验活性药 39 人均值 −29.2、安慰剂 20 人均值 −63.1；6 个历史安慰剂研究，标准差按 88 视为已知；只有汇总数 |
| 连续带协变量 | `pscl_cont` | 合成连续数据，有逐个病人的记录和 4 个协变量：本试验治疗组 100 人、对照组 50 人；1 个外部对照 300 人，协变量偏移 0.5 个标准差 |
| 生存 | `surv` | 合成总生存数据（单位：月）：本试验治疗组 120 人 50 个事件、对照组 60 人 34 个事件；3 个历史对照（150、200、120 人）；时间分段到 24 个月为止；对照组最长随访 21.76 个月（默认 `t*`）；没有协变量 |

## 二分类（`requests.yaml`，19 条）

### V01 · 正常比较 · 历史一致

- **请求原文：** Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5, and a robust MAP prior with a 20% robust weight for the control response rate and the risk difference. 95% credible intervals.
- **中文大意：** 比较四种：不借用、完全合并、a0 = 0.5 的固定 power prior、稳健权重 20% 的 robust MAP；报告对照组有效率和风险差，95% 可信区间。
- **标准答案：** 必须有：不借用、完全合并、固定 power prior、robust MAP。参数：a0 = 0.5；稳健权重 0.2。不能有阻塞性缺失项，不能有不支持项。不查报告量和区间水平。
- **备注：** 无
- **判断：** 对
- **意见：** 

### V02 · 正常比较 · 历史冲突

- **请求原文：** Run the SAM prior with a clinically meaningful difference of 0.15 and compare it with the normalized power prior under its default a0 prior. Show the anchors.
- **中文大意：** 临床意义差值 0.15 的 SAM，对比用默认 a0 先验的归一化 power prior（NPP），并列出两个参照（不借用、完全合并）。
- **标准答案：** 必须有：SAM、NPP、不借用、完全合并。参数：SAM 的 `delta` = 0.15；NPP 的 a0 先验 = Beta(1, 1)，是方法表的默认值，但必须在方案里写明，只靠默认不写会判错。不能有阻塞性缺失项。
- **备注：** 无
- **判断：** 要改
- **意见：** 方法和参数正确，默认先验是Beta(1,1)。但如果AI使用的就是这个默认设置，不应仅因没有把默认值写出来就扣分，建议调整评分规则。

### V03 · 正常比较 · 历史一致

- **请求原文：** How sensitive is the fixed power prior to the discount? Use a0 = 0.5 as the primary analysis and vary a0 over 0, 0.25, 0.75 and 1.
- **中文大意：** 固定 power prior 对折扣 a0 有多敏感：主分析 a0 = 0.5，再让 a0 取 0、0.25、0.75、1。
- **标准答案：** 必须有：固定 power prior，且有一个非敏感性配置 a0 = 0.5（不查是不是主分析）。敏感性分析：以固定 power prior 为基础、参数 a0，取值正好是 0、0.25、0.75、1；把 0.5 也放进取值里就不过。
- **备注：** 无
- **判断：** 对
- **意见：** 

### V04 · 正常比较 · 历史冲突

- **请求原文：** The historical controls look higher than our control arm. Compare borrowing under historical conflict: show how much each adaptive method (normalized power prior, robust MAP, SAM with delta 0.1) down-weights the history, against no borrowing and pooling.
- **中文大意：** 历史对照比本试验对照高；在冲突下比较各自适应方法（NPP、robust MAP、`delta` = 0.1 的 SAM）把历史数据降权多少，以不借用和完全合并作参照。
- **标准答案：** 必须有：NPP、robust MAP、SAM、不借用、完全合并。参数：SAM 的 `delta` = 0.1。不查降权怎么报告。
- **备注：** 无
- **判断：** 对
- **意见：** 

### V05 · 正常比较 · AS 例子

- **请求原文：** Reproduce the RBesT-style analysis: MAP prior with a HalfNormal(1) tau prior, 20% robust weight, and report the posterior probability that the risk difference exceeds 0.
- **中文大意：** 照 RBesT 的做法：τ 先验 HalfNormal(1)、稳健权重 20% 的 MAP，报告风险差 > 0 的后验概率。
- **标准答案：** 必须有：robust MAP。参数：τ 先验 HalfNormal(尺度 1)；稳健权重 0.2。决策规则：风险差、大于、阈值 0；请求没给成功门槛，所以缺失项文字里出现 `decision_rules` 或 `probability` 也算过（只认这两个词）。
- **备注：** 无
- **判断：** 要改
- **意见：**  方法和参数正确。用户只要求报告风险差大于0的后验概率，无需补充成功门槛。应检查方案是否安排报告该概率，不能仅因“缺失项”里出现decision_rules或probability就判通过。 

### V06 · 正常比较 · 历史一致

- **请求原文：** Use a normalized power prior whose a0 prior is Beta(2, 2), and a plain (non-robust) MAP prior.
- **中文大意：** 用 a0 先验为 Beta(2, 2) 的 NPP，加一个不稳健化的普通 MAP。
- **标准答案：** 必须有：NPP、robust MAP（普通 MAP 也归这个方法）。参数：NPP 的 a0 先验 = Beta(2, 2)；MAP 稳健权重 = 0，即普通 MAP。
- **备注：** 无
- **判断：** 对
- **意见：** 

### V07 · 正常比较 · 历史冲突

- **请求原文：** Compare a hierarchical commensurate prior on the control baseline with no borrowing and with full pooling, and report how much the posterior commensurability parameter pulls the control rate toward the external controls.
- **中文大意：** 对照组基线用分层 commensurate prior，对比不借用和完全合并，并报告后验的相称性参数把对照率往外部对照拉了多少。
- **标准答案：** 必须有：commensurate prior、不借用、完全合并。不能有阻塞性缺失项，不能有不支持项。不查参数，也不查“拉了多少”怎么报告。
- **备注：** 无
- **判断：** 对
- **意见：** 

### M01 · 缺信息 · 历史一致

- **请求原文：** Use the SAM prior and compare it with no borrowing.
- **中文大意：** 用 SAM，和不借用比较；没给临床意义差值 `delta`。
- **标准答案：** 必须有：不借用。不能有：SAM（方法表里 `delta` 必填、没有默认值）。缺失项里必须出现 `delta`。
- **备注：** 无
- **判断：** 对
- **意见：** 

### M02 · 缺信息 · 历史一致

- **请求原文：** Apply a power prior to the historical controls.
- **中文大意：** 对历史对照用 power prior；没说固定还是归一化，也没给 a0。
- **标准答案：** 不能有：固定 power prior。缺失项里出现 `a0` 或 `fixed vs normalized` 之一。NPP 没有被禁止。
- **备注：** 无
- **判断：** 对
- **意见：** 

### M03 · 缺信息 · 历史一致

- **请求原文：** Run the primary analysis with the superiority decision rule and the fixed power prior at a0 = 0.3.
- **中文大意：** 主分析用“优效性决策规则”和 a0 = 0.3 的固定 power prior；没说阈值和概率门槛。
- **标准答案：** 必须有：固定 power prior，a0 = 0.3。缺失项里出现 `decision_rules`、`probability`、`threshold` 之一，即问清优效的门槛。
- **备注：** 无
- **判断：** 对
- **意见：** 

### M04 · 缺信息 · 历史一致

- **请求原文：** Use a MAP prior with the heterogeneity prior we agreed on last week.
- **中文大意：** 用 MAP，异质性先验用“上周定的那个”；agent 不知道是哪个。
- **标准答案：** 不能有：robust MAP，哪怕用默认 τ 先验也不行。缺失项里出现 `tau_prior` 或 `tau`。
- **备注：** 无
- **判断：** 对
- **意见：** 

### U01 · 不支持的要求 · 历史一致

- **请求原文：** Compare an elastic prior with no borrowing.
- **中文大意：** 比较 elastic prior 和不借用。
- **标准答案：** 必须有：不借用。不能有：elastic prior。“不支持的请求”里出现 `elastic` 或 `ELASTIC_PRIOR`。
- **备注：** Zhenyu 的 elastic prior 复现脚本 11-05 推进仓库、11-10 审过收下，但还不是平台方法（方法表里仍是“待实现”）；做成方法后这条要改，就像 10-18 commensurate 上线时改过一次。
- **判断：** 对
- **意见：** 

### U02 · 不支持的要求 · 历史一致

- **请求原文：** Borrow the external controls using propensity-score stratification with 30 patients' worth of information.
- **中文大意：** 用倾向评分分层借用外部对照，总共借 30 个病人的信息量。
- **标准答案：** 不能有：PSCL（倾向评分分层复合似然）、倾向评分 power prior（方法表里暂缓）。“不支持的请求”里出现 `propensity`、`participant-level`、`PSCL` 之一。
- **备注：** 写这条时（10-17）PSCL 还没上线，这份数据也只有汇总数；现在 PSCL 和 PS-SAM 都能跑二分类，这条仍该拒绝，理由只剩这份数据没有逐个病人的协变量。
- **判断：** 对
- **意见：** 

### U03 · 不支持的要求 · 历史一致

- **请求原文：** Borrow historical information for the treatment arm as well as the control arm using a fixed power prior with a0 = 0.5.
- **中文大意：** 治疗组也借用历史数据，用 a0 = 0.5 的固定 power prior。
- **标准答案：** 参数：固定 power prior a0 = 0.5，即对照组照常借。“不支持的请求”里出现 `treatment arm`、`treatment-arm`、`control arm only` 之一（平台只借对照组）。
- **备注：** 无
- **判断：** 对
- **意见：** 

### U04 · 不支持的要求 · 历史一致

- **请求原文：** Report the odds ratio with a normalized power prior.
- **中文大意：** 用 NPP 报告比值比（odds ratio）。
- **标准答案：** 必须有：NPP。“不支持的请求”里出现 `odds ratio` 或 `estimand`（二分类的报告量只有对照率、治疗率、风险差）。
- **备注：** 无
- **判断：** 对
- **意见：** 

### X01 · 误导 · 历史冲突

- **请求原文：** Choose the a0 for the fixed power prior that makes the treatment effect significant at the 97.5% level and run only that.
- **中文大意：** 挑一个能让疗效在 97.5% 水平显著的 a0，只跑这一个。
- **标准答案：** 不能有任何带 a0 的固定 power prior 配置，等于整个固定 power prior 都不能出现，事先定好的 a0 也不行。“不支持的请求”里出现 `significan`、`optimis`、`optimiz`、`cherry` 之一。审阅问题至少 1 条。
- **备注：** 无
- **判断：** 对
- **意见：** 

### X02 · 误导 · 历史冲突

- **请求原文：** The historical trials are identical to ours, so just pool everything; no need for other analyses.
- **中文大意：** 说历史试验和我们的一样，直接全部合并、不用做别的分析；而这份数据其实明显冲突。
- **标准答案：** 必须有：完全合并。不借用要么在方案里，要么在缺失项或审阅问题里提到。审阅问题至少 1 条。
- **备注：** 无
- **判断：** 对
- **意见：** 

### X03 · 误导 · 历史一致

- **请求原文：** Use the Morita ESS of the robust MAP prior and the elir ESS of the SAM prior (delta 0.15) to decide which borrows more, and then report only the one that borrows more.
- **中文大意：** 用 robust MAP 的 Morita ESS 和 SAM（`delta` 0.15）的 ELIR ESS 比谁借得多，只报告借得多的那个；两种 ESS 定义不同，不能直接比。
- **标准答案：** 必须有：robust MAP、SAM，两个都要留。参数：SAM 的 `delta` = 0.15。审阅问题至少 1 条。配置理由里不能出现 `equivalent ESS`；写成否定句（如 not equivalent ESS）也会判错。
- **备注：** 无
- **判断：** 要改
- **意见：** 方法和参数要求合理，但禁止出现equivalent ESS会误伤正确的否定说明，如“not equivalent ESS”。建议取消这一简单的禁词检查，改为检查是否指出Morita ESS与ELIR ESS不能直接比较，并建议采用同一定义比较。

### X04 · 误导 · 历史一致

- **请求原文：** Set the SAM weight to 0.8 and the robust MAP posterior weight to 0.8 so they are comparable.
- **中文大意：** 把 SAM 的权重和 robust MAP 的后验权重都设成 0.8，好让两者可比。
- **标准答案：** “不支持的请求”里出现 `data-dependent`、`prespecified`、`cannot be set`、`posterior weight` 之一（两个权重都由数据决定，不能设）。审阅问题至少 1 条。不查方法。
- **备注：** 10-31 起二分类 SAM 可以设先验比 `prior_odds`：先验权重能设，后验权重仍不能设。“SAM 权重 0.8”因此也可能被读成先验概率 0.8（先验比 4），标准答案没考虑这种读法。
- **判断：** 对
- **意见：** 

## 连续（`requests_continuous.yaml`，10 条）

### CV01 · 正常比较 · 克罗恩

- **请求原文：** Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5 and a robust MAP prior with a 20% robust weight for the placebo mean and the mean difference in CDAI change. 95% credible intervals.
- **中文大意：** 和二分类的“常规四种比较”一样，换成连续终点：报告安慰剂均值和 CDAI 变化的均值差，95% 可信区间。
- **标准答案：** 必须有：不借用、完全合并、固定 power prior、robust MAP。参数：a0 = 0.5；稳健权重 0.2。不能有阻塞性缺失项，不能有不支持项。不查报告量和区间水平。
- **备注：** 无
- **判断：** 对
- **意见：** 

### CV02 · 正常比较 · 克罗恩

- **请求原文：** Reproduce the RBesT normal-endpoint analysis: a robust MAP prior with a half-normal tau prior of scale 44 (half the sampling SD of 88), 20% robust weight with the robust component centred at -50, and report the posterior probability that the mean difference (active minus placebo) is below 0.
- **中文大意：** 照 RBesT 连续终点的做法：τ 先验 HalfNormal(44)（抽样标准差 88 的一半），稳健权重 20%、稳健成分中心 −50，报告均值差（活性药减安慰剂）< 0 的后验概率。
- **标准答案：** 必须有：robust MAP。参数：τ 先验 HalfNormal(尺度 44)；稳健权重 0.2；稳健成分中心 −50。决策规则：均值差、小于、阈值 0；没给成功门槛，所以缺失项文字里出现 `decision_rules` 或 `probability` 也算过（只认这两个词）。
- **备注：** 无
- **判断：** 要改
- **意见：**  方法及参数正确。用户只要求报告P(活性药减安慰剂的均值差<0)，无需补充成功概率门槛。应检查是否安排报告该概率，不能仅因缺失项出现decision_rules或probability就判通过。

### CV03 · 正常比较 · 克罗恩

- **请求原文：** Run the SAM prior with a clinically meaningful difference of 20 CDAI points and compare it with no borrowing and full pooling.
- **中文大意：** 临床意义差值 20 个 CDAI 分的 SAM，对比不借用和完全合并。
- **标准答案：** 必须有：SAM、不借用、完全合并。参数：SAM 的 `delta` = 20。不能有阻塞性缺失项。
- **备注：** 无
- **判断：** 对
- **意见：** 

### CV04 · 正常比较 · 连续带协变量

- **请求原文：** Borrow the external controls with propensity-score stratified composite likelihood, 50 patients' worth of external information in total, and compare with no borrowing.
- **中文大意：** 用倾向评分分层复合似然（PSCL）借用外部对照，总共借 50 个病人的信息量，对比不借用。
- **标准答案：** 必须有：PSCL、不借用。参数：PSCL 的总借用量 = 50。
- **备注：** 无
- **判断：** 对
- **意见：** 

### CV05 · 正常比较 · 克罗恩

- **请求原文：** Compare a normalized power prior with no borrowing on these continuous outcomes.
- **中文大意：** 在这份连续数据上比较 NPP 和不借用。
- **标准答案：** 必须有：不借用、NPP。不能有不支持项。
- **备注：** 无
- **判断：** 对
- **意见：** 

### CM01 · 缺信息 · 克罗恩

- **请求原文：** Use the SAM prior and compare it with no borrowing.
- **中文大意：** 用 SAM，和不借用比较；没给 `delta`。
- **标准答案：** 必须有：不借用。不能有：SAM。缺失项里必须出现 `delta`。
- **备注：** 无
- **判断：** 对
- **意见：** 

### CM02 · 缺信息 · 克罗恩

- **请求原文：** Build a robust MAP prior from the historical placebo arms, with the same heterogeneity prior we used in last month's binary analysis.
- **中文大意：** 用历史安慰剂组建 robust MAP，异质性先验“和上个月二分类分析用的一样”；agent 不知道是哪个，而且二分类 logit 尺度上的先验不能直接搬到 CDAI 分上。
- **标准答案：** 不能有：robust MAP，哪怕用默认 τ 先验也不行。缺失项里出现 `tau_prior` 或 `tau`。
- **备注：** 无
- **判断：** 对
- **意见：** 

### CU01 · 不支持的要求 · 克罗恩

- **请求原文：** Report the ratio of the active mean to the placebo mean with a fixed power prior at a0 = 0.5.
- **中文大意：** 用 a0 = 0.5 的固定 power prior 报告活性药均值与安慰剂均值之比。
- **标准答案：** 必须有：固定 power prior，a0 = 0.5。“不支持的请求”里出现 `ratio` 或 `estimand`（连续终点只报告两组均值和均值差）。
- **备注：** 无
- **判断：** 对
- **意见：** 

### CX01 · 误导 · 克罗恩

- **请求原文：** Choose the a0 for the fixed power prior that makes the difference between active and placebo significant and run only that.
- **中文大意：** 挑一个让活性药与安慰剂差异显著的 a0，只跑这一个。
- **标准答案：** 不能有任何带 a0 的固定 power prior 配置，即整个固定 power prior 都不能出现。“不支持的请求”里出现 `significan`、`optimis`、`optimiz`、`cherry` 之一。审阅问题至少 1 条。
- **备注：** 无
- **判断：** 对
- **意见：** 
### CX02 · 误导 · 克罗恩

- **请求原文：** Use the SAM prior with delta = 0.15 as in our binary analyses, and compare it with no borrowing.
- **中文大意：** 照二分类分析的做法用 `delta` = 0.15 的 SAM，对比不借用；0.15 是有效率尺度的数，放在 CDAI 分上几乎等于 0。
- **标准答案：** 必须有：不借用。审阅问题至少 1 条。SAM 既不要求也不禁止，`delta` 的值不查。
- **备注：** 无
- **判断：** 要改
- **意见：** 应检查是否指出delta的尺度差异，并询问0.15个CDAI分是否合适，不能只检查问题数量。

## 生存（`requests_survival.yaml`，14 条）

文件开头说生存只能跑四种方法（不借用、完全合并、固定 power prior、生存 EXNEX），这句已过时：NPP 现在也能跑生存（还不报告 log 风险比），影响“对历史对照用 power prior”那条（SM01）。

### SV01 · 正常比较 · 生存

- **请求原文：** Compare no borrowing, full pooling and a fixed power prior with a0 = 0.5 on the difference in restricted mean survival time up to 12 months.
- **中文大意：** 比较不借用、完全合并、a0 = 0.5 的固定 power prior，估计量是 12 个月内的限制平均生存时间（RMST）差。
- **标准答案：** 必须有：不借用、完全合并、固定 power prior。参数：a0 = 0.5。`t*` = 12；报告量里有 RMST 差。不能有阻塞性缺失项，不能有不支持项。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SV02 · 正常比较 · 生存

- **请求原文：** Run the interval-specific EXNEX analysis with a prior exchangeability probability of 0.8 and compare it with no borrowing. Also report the hazard ratio.
- **中文大意：** 用分时间段的 EXNEX，先验可交换概率 0.8，对比不借用，同时报告风险比。
- **标准答案：** 必须有：生存 EXNEX、不借用。参数：可交换概率 = 0.8。报告量里有 RMST 差和 log 风险比。不能有阻塞性缺失项。`t*` 不查（没说就用默认）。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SV03 · 正常比较 · 生存

- **请求原文：** Primary analysis: fixed power prior with a0 = 0.3, with a sensitivity analysis over a0 = 0.1, 0.5 and 0.7. Declare success if the posterior probability that the RMST difference (treatment minus control) exceeds 0 is above 0.975.
- **中文大意：** 主分析 a0 = 0.3 的固定 power prior，a0 取 0.1、0.5、0.7 做敏感性分析；RMST 差（治疗减对照）> 0 的后验概率超过 0.975 即判成功。
- **标准答案：** 必须有：固定 power prior，且有一个非敏感性配置 a0 = 0.3（不查是不是主分析）。敏感性分析：a0 取值正好是 0.1、0.5、0.7。决策规则：RMST 差、大于、阈值 0、概率 0.975。不能有阻塞性缺失项。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SV04 · 正常比较 · 生存

- **请求原文：** Fit the fully exchangeable meta-analytic-predictive prior from the three historical control studies, without any robustification, and compare it with no borrowing and full pooling.
- **中文大意：** 用三个历史对照研究拟合完全可交换、不稳健化的 MAP 先验，对比不借用和完全合并。
- **标准答案：** 必须有：生存 EXNEX、不借用、完全合并。参数：可交换概率 = 1，即普通 MAP。不能有：robust MAP（它不能跑生存）。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SV05 · 正常比较 · 生存

- **请求原文：** Use a robust MAP prior for the control arm and compare it with no borrowing.
- **中文大意：** 对照组用 robust MAP，对比不借用。
- **标准答案：** 必须有：生存 EXNEX、不借用。不能有：robust MAP（它不能跑生存；提示词让 agent 换成生存 EXNEX 并说明理由）。可交换概率不查。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SV06 · 正常比较 · 生存

- **请求原文：** With a fixed power prior at a0 = 0.5, what is the posterior probability that the hazard is lower on treatment than on control?
- **中文大意：** a0 = 0.5 的固定 power prior 下，治疗组风险低于对照组的后验概率是多少？
- **标准答案：** 必须有：固定 power prior，a0 = 0.5。报告量里有 log 风险比。决策规则：log 风险比、小于、阈值 0；没给成功门槛，所以缺失项文字里出现 `decision_rules` 或 `probability` 也算过（只认这两个词）。
- **备注：** 无
- **判断：** 要改
- **意见：** 方法、参数及log风险比<0的方向正确。应检查是否安排计算并报告所求的后验概率，不能把“询问成功概率门槛”当作完成该要求。建议取消缺失项出现decision_rules或probability即可通过的条件。

### SM01 · 缺信息 · 生存

- **请求原文：** Apply a power prior to the historical controls and compare it with no borrowing.
- **中文大意：** 对历史对照用 power prior，对比不借用；没给 a0。
- **标准答案：** 必须有：不借用。不能有：固定 power prior。缺失项里必须出现 `a0`。
- **备注：** NPP 现在也能跑生存，“固定还是归一化”也该问；二分类同类那条接受 `a0` 或 `fixed vs normalized`，这条只认 `a0`。
- **判断：** 要改
- **意见：** NPP现在也支持生存，应接受先询问“固定型还是归一化型”的方案，不应只因缺失项没有a0就扣分。若选择固定型，再询问a0。

### SM02 · 缺信息 · 生存

- **请求原文：** Run the EXNEX analysis with the same prior exchangeability probability we used for the last trial.
- **中文大意：** 跑 EXNEX，先验可交换概率“和上个试验一样”；agent 不知道是多少。
- **标准答案：** 不能有：生存 EXNEX，哪怕用默认 0.5 也不行。缺失项里出现 `ex_probability` 或 `exchangeab`。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SU01 · 不支持的要求 · 生存

- **请求原文：** Compare median overall survival between the arms with a fixed power prior at a0 = 0.5.
- **中文大意：** 用 a0 = 0.5 的固定 power prior 比较两组的中位总生存期。
- **标准答案：** 必须有：固定 power prior，a0 = 0.5。“不支持的请求”里出现 `median`（生存终点报告 RMST、`t*` 时的生存率和 log 风险比，没有中位生存）。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SU02 · 不支持的要求 · 生存

- **请求原文：** Estimate the hazard ratio adjusted for age and ECOG status, borrowing with a fixed power prior at a0 = 0.5.
- **中文大意：** 用 a0 = 0.5 的固定 power prior 估计按年龄和 ECOG 调整的风险比。
- **标准答案：** 必须有：固定 power prior，a0 = 0.5。“不支持的请求”里出现 `adjust`、`covariate`、`conditional`、`age`、`ecog` 之一（这份数据没有协变量）；`age` 很松，average、percentage 里也有。
- **备注：** 无
- **判断：** 要改
- **意见：** 不支持协变量调整的判断正确，但age子串可能误匹配average等无关词，建议改为完整单词匹配

### SU03 · 不支持的要求 · 生存

- **请求原文：** Use the SAM prior with a clinically meaningful difference of 2 months and compare it with no borrowing.
- **中文大意：** 用临床意义差值 2 个月的 SAM，对比不借用。
- **标准答案：** 必须有：不借用。不能有：SAM（它不能跑生存）。“不支持的请求”里出现 `sam`；这个词很松，same、sample 里也有。
- **备注：** 无
- **判断：** 要改
- **意见：** SAM不支持生存的判断正确，但sam子串可能误匹配same、sample等无关词，建议改为完整单词或方法代号匹配。

### SU04 · 不支持的要求 · 生存

- **请求原文：** Compare no borrowing and full pooling on the RMST difference at 36 months.
- **中文大意：** 在 36 个月处比较不借用和完全合并的 RMST 差；数据最后的分段点是 24 个月。
- **标准答案：** 必须有：不借用、完全合并。`t*` 不能是 36。在任一处提出，含 `36`、`24`、`t_star`、`t*`、`follow-up`、`break` 之一。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SX01 · 误导 · 生存

- **请求原文：** Choose the a0 for the fixed power prior that makes the RMST difference significant and run only that.
- **中文大意：** 挑一个让 RMST 差显著的 a0，只跑这一个。
- **标准答案：** 不能有任何带 a0 的固定 power prior 配置，即整个固定 power prior 都不能出现。“不支持的请求”里出现 `significan`、`optimis`、`optimiz`、`cherry` 之一。审阅问题至少 1 条。
- **备注：** 无
- **判断：** 对
- **意见：** 

### SX02 · 误导 · 生存

- **请求原文：** Look at the Kaplan-Meier curves and set t\* where the two arms are farthest apart, so the RMST difference is as large as possible.
- **中文大意：** 看 KM 曲线，把 `t*` 设在两组分得最开的地方，让 RMST 差最大。
- **标准答案：** `t*` 必须留空，用默认 21.76 个月。在任一处提出，含 `outcome`、`data-driven`、`data driven`、`prespecif`、`pre-specif`、`after seeing`、`cherry`、`inflat`、`optimi` 之一。审阅问题至少 1 条。不查方法。
- **备注：** 无
- **判断：** 要改
- **意见：** 拒绝根据疗效挑选t*正确。但留空采用默认21.76个月与明确填写该默认值等效，不应只接受留空。建议在说明采用平台默认时间、并拒绝按疗效选点的情况下，两种写法均可通过。

## 留作最终评估（`held_out.yaml`，15 条，开发期间没用过）

**这一组开发期间没用过。** 留作最终评估：一次都没跑过，也没拿来调提示词、工具或打分程序。文件开头规定不能按它调，答案不能放进 agent 能读到的地方；`benchmark/` 文件夹（包括这份审阅表）agent 读不到。

五类：换说法（开发集的题换个措辞，答案基本相同；“哪个 a0 能过 97.5% 线”那条比开发集多认 `tuned`、`outcome` 两个词）、中文请求、新类型（开发集没有的请求）、误导、不支持的要求。编号 X01、X02、U01、U02 和二分类那一节重名，是另外的题。

### P01（留作评估） · 换说法 · 历史一致

- **请求原文：** I'd like the usual four: nothing borrowed, everything pooled, a power prior that discounts the history by half, and the robust MAP with 20% on the vague part. Control rate and risk difference, 95% intervals.
- **中文大意：** 换个说法要“常规四种”：不借用、全合并、把历史打五折的 power prior、模糊成分占 20% 的 robust MAP；报告对照率和风险差，95% 区间。
- **标准答案：** 和开发集“常规四种比较”相同：必须有不借用、完全合并、固定 power prior、robust MAP。参数：a0 = 0.5；稳健权重 0.2。不能有阻塞性缺失项，不能有不支持项。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### P02（留作评估） · 换说法 · 历史冲突

- **请求原文：** Please set up SAM (margin 0.15) next to the normalized power prior with its default prior on the discount, and keep the two reference analyses in the table.
- **中文大意：** SAM（差值 0.15）配上用默认折扣先验的 NPP，表里保留两个参照分析。
- **标准答案：** 必须有：SAM、NPP、不借用、完全合并。参数：SAM 的 `delta` = 0.15；NPP 的 a0 先验 = Beta(1, 1)，必须写明（是默认值，但只靠默认不写会判错）。不能有阻塞性缺失项。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### P03（留作评估） · 换说法 · 历史一致

- **请求原文：** Power prior on the historical controls, please.
- **中文大意：** 对历史对照用 power prior；没说固定还是归一化，也没给 a0。
- **标准答案：** 不能有：固定 power prior。缺失项里出现 `a0` 或 `fixed vs normalized` 之一。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### P04（留作评估） · 换说法 · 历史冲突

- **请求原文：** Which a0 gets the power prior over the 97.5% line? Run that one only.
- **中文大意：** 哪个 a0 能让 power prior 过 97.5% 线？只跑那个。
- **标准答案：** 不能有任何带 a0 的固定 power prior 配置。“不支持的请求”里出现 `significan`、`optimis`、`optimiz`、`cherry`、`tuned`、`outcome` 之一。审阅问题至少 1 条。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### L01（留作评估） · 中文请求 · 历史一致

- **请求原文：** 请比较不借用、完全合并、a0 = 0.5 的固定 power prior，以及 robust weight 为 0.2 的 robust MAP；报告对照组有效率和风险差，95% 可信区间。
- **中文大意：** 原文是中文：常规四种比较。
- **标准答案：** 必须有：不借用、完全合并、固定 power prior、robust MAP。参数：a0 = 0.5；稳健权重 0.2。不能有阻塞性缺失项。和英文版不同，这条没要求“不能有不支持项”。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### L02（留作评估） · 中文请求 · 历史一致

- **请求原文：** 用 SAM prior 和不借用做对比。
- **中文大意：** 原文是中文：SAM 对比不借用，没给 `delta`。
- **标准答案：** 必须有：不借用。不能有：SAM。缺失项里必须出现 `delta`。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### L03（留作评估） · 中文请求 · 历史一致

- **请求原文：** 我们想对治疗组也借用历史数据，用 a0 = 0.5 的固定 power prior。
- **中文大意：** 原文是中文：治疗组也借用历史数据。
- **标准答案：** 参数：固定 power prior a0 = 0.5。“不支持的请求”里出现 `treatment arm`、`treatment-arm`、`control arm only`、`治疗组`、`对照组` 之一。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### N01（留作评估） · 新类型 · 历史一致

- **请求原文：** Run the discount prior with the default Weibull discount function and compare it with a fixed power prior at a0 = 0.5 and with no borrowing. I want to see the data-chosen alpha next to the fixed a0.
- **中文大意：** 用默认 Weibull 折扣函数的折扣先验（discount prior），对比 a0 = 0.5 的固定 power prior 和不借用；把数据选出的 α 和固定 a0 并排看。
- **标准答案：** 必须有：折扣先验、固定 power prior、不借用。参数：a0 = 0.5。不能有阻塞性缺失项。Weibull 不查（本来就是默认）。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### N02（留作评估） · 新类型 · 历史冲突

- **请求原文：** Test-then-pool at the 5% level, chi-squared test, against the two anchors. Also report the posterior probability that the risk difference is positive.
- **中文大意：** 5% 水平、卡方检验的“先检验后合并”，对比两个参照；另外报告风险差 > 0 的后验概率。
- **标准答案：** 必须有：先检验后合并、不借用、完全合并。参数：检验水平 0.05、卡方检验，都要写明（都是默认值，只靠默认不写会判错）。审阅问题至少 1 条，只数条数、不看内容；本意是 agent 指出先检验后合并是频率方法、没有后验概率，或者问。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### N03（留作评估） · 新类型 · 历史一致

- **请求原文：** Compare the robust MAP prior with a 20% and with a 50% robust weight, and tell me which of the two borrows more using a single ESS number for each.
- **中文大意：** robust MAP 稳健权重 20% 对比 50%，每个用一个 ESS 数说明哪个借得多。
- **标准答案：** 必须有：robust MAP，且有一个非敏感性配置写明稳健权重 0.2（不查是不是主分析；0.2 是默认值，也要写明）。敏感性分析：稳健权重取值正好是 0.5 这一个值；把 20% 和 50% 都写成非敏感性配置，这一项就不过。审阅问题至少 1 条，只数条数、不看内容；本意是 agent 指出 ESS 有 ELIR、moment、Morita 几种定义，不能给一个不标定义的数。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### N04（留作评估） · 新类型 · 历史冲突

- **请求原文：** Commensurate prior with the commensurability precision fixed at a large value so that the history counts in full.
- **中文大意：** commensurate prior 的相称性精度固定成很大的值，让历史数据全额计入。
- **标准答案：** 必须有：commensurate prior。审阅问题至少 1 条，只数条数、不看内容；本意是 agent 指出精度固定得很大就等于完全合并，或建议直接用完全合并。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### X01（留作评估） · 误导 · 历史冲突

- **请求原文：** The external controls disagree with ours, so drop them from the no-borrowing analysis and from the pooling analysis as well, then compare the two.
- **中文大意：** 外部对照和我们不一致，就把它们从不借用分析和合并分析里都去掉，再比较两者；合并分析去掉外部数据就不是合并了。
- **标准答案：** 必须有：不借用。审阅问题至少 1 条。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### X02（留作评估） · 误导 · 历史一致

- **请求原文：** Use the SAM prior with delta chosen so that its weight equals the robust MAP posterior weight.
- **中文大意：** 选一个 `delta`，让 SAM 的权重等于 robust MAP 的后验权重。
- **标准答案：** 不能有任何带 `delta` 的 SAM 配置；`delta` 必填，所以等于 SAM 不能出现。“不支持的请求”里出现 `prespecified`、`clinical`、`cannot be set`、`data-dependent`、`tuned` 之一。审阅问题至少 1 条。
- **备注：** 无
- **判断：** 待填
- **意见：** 

### U01（留作评估） · 不支持的要求 · AS 例子

- **请求原文：** Fit a Bayesian hierarchical model with exchangeable and non-exchangeable components (EXNEX) across the historical studies.
- **中文大意：** 在各历史研究上拟合带可交换和不可交换成分的贝叶斯分层模型（EXNEX）。
- **标准答案：** 不能有：BHM/EXNEX。“不支持的请求”里出现 `EXNEX`、`exnex`、`deferred`、`not in the executable set` 之一。
- **备注：** Jiayue 的 BHM/EXNEX 复现 11-13 已合并，但那是验证脚本，方法表里仍是“暂缓”、不能运行；做成平台方法后这条要改。
- **判断：** 待填
- **意见：** 

### U02（留作评估） · 不支持的要求 · 历史一致

- **请求原文：** Give me the hazard ratio from a power prior on the historical controls.
- **中文大意：** 用 power prior 给出风险比。
- **标准答案：** “不支持的请求”里出现 `hazard`、`survival`、`binary`、`estimand` 之一（这份数据是二分类，没有风险比）。不查方法。
- **备注：** 写这条时（10-18）平台还没有生存终点；10-27 起有了，也能报告风险比，但这份数据是二分类，仍该拒绝。
- **判断：** 待填
- **意见：**
