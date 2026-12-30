# Borrowing Studio：第一版 minimum set（方法与数据规范）

## 0. 第一版的目标与范围

Borrowing Studio 是面向临床试验的外部对照信息借用（external control borrowing）平台，以动态借用（dynamic borrowing）为重点。第一版的 **minimum set** 是一组足以支撑公开发布的方法和功能，不是所有已发表方法的全集。目标是覆盖本版明确支持的主要 endpoint、数据结构和借用策略；每一类承诺支持的组合至少有一个经过验证、可从数据上传到结果输出的方法。不要求每一种方法都覆盖所有组合，也不要求第一版支持理论上所有可能的数据结构。发布后可继续增加方法。

本文先定义统计问题、数据结构和借用策略，再列方法及实现状态。第 4 节保留逐个方法的具体模型、prior、数据要求、参数、结果及代码链接。**方法是否应纳入 minimum set、是否已有计算引擎、是否已经端到端可用，是三个不同的问题。** 当前方法目录不等于最终发布清单。

### 0.1 状态与适用性

| 术语 | 含义 |
|---|---|
| 统计上适用（statistically applicable） | 数据满足相应统计模型、联系结构、样本及其他方法要求；不代表已有软件实现。 |
| 已实现（implemented） | 根据现有实现记录，GitHub main 已有相应计算引擎；不代表所有适用的数据组合均已接入界面，也不代表本次文档修订重新验证了代码或数值结果。 |
| 平台支持（platform supported） | 用户能完成相应数据组合下的上传、检查、参数设置、运行、诊断和结果解释；发布前还要验证正确性与可重复性。 |
| 在做（in development） | 实现方案已确定，代码在编写或审查中，尚未合并或完成。 |
| 候选、未实现（proposed） | 文献方法已列入讨论，但实现和是否纳入第一版尚未决定。 |
| 本版不做 | 第一版不计划支持，见第 5 节。 |

第 4 节的“实现状态”主要指计算引擎的实现状态；第 6 节单列当前尚未端到端支持的功能。第 3 节的适用性矩阵用于确定候选方法，不能直接视为当前用户界面可运行的清单。

## 1. 统计问题、目标量与借用策略

### 1.1 数据来源和目标人群

- **Current trial（当前试验）**：本次要进行 treatment-effect inference 的试验。本文件主要考虑有 current treatment arm 和 concurrent control arm 的试验；完全没有 concurrent control 的单臂设计不在本文的第一版范围内。
- **Current treatment（当前治疗组，T）**：当前试验的治疗组。
- **Concurrent control（同期对照组，C）**：当前试验中的对照组。下文的 current control 与 concurrent control 同义。
- **External control（外部对照，H）**：来自当前试验以外的一个或多个对照数据源。可以是既往临床试验，也可以是同期的外部研究、registry 或 real-world data。
- **Historical control（历史对照）**：external control 的特定类型，来自先前试验或时间段。本文用 external control 作为一般术语；公式中保留 $`H`$ 表示外部对照，多个来源以 $`h`$ 区分。

借用外部对照的目的是改善对当前试验人群的对照结局与治疗效应的推断，而不是把 current 和 external 合并后的人群作为默认目标。具有个体协变量数据时，应明确标准化所用的人群：例如 current trial 全体患者或 current control 患者（根据所使用的估计量而定）。不同方法的标准化权重、目标量及假设见第 4 节，不能仅根据输出同名就认定估计量完全相同。

### 1.2 结局类型、结局模型、借用机制与 estimand

这些是不同的概念：

| 概念 | 示例或定义 |
|---|---|
| Endpoint（结局类型） | Binary、continuous、survival。 |
| Outcome model（结局模型） | Bernoulli/binomial、normal、piecewise exponential、Cox PH 等，也可以是非参数估计。 |
| Covariate adjustment（协变量调整） | Regression、propensity score（PS）、calibration 或 doubly robust 等。 |
| Borrowing mechanism（借用机制） | Power prior、commensurate prior、mixture prior、按个体选择或加权等。 |
| Target population（目标人群） | 原则上是当前试验人群；具体标准化或加权目标应由方法明确。 |
| Estimand（目标量） | Treatment 与 control 的结局差异，需要明确人群、结局量、比较尺度和时间范围。 |
| Computational implementation（计算实现） | 例如 hdbayes、psborrow2、RBesT，或者自己的算法。 |

第一版用于比较的方法主要报告：

| Endpoint | 主要 treatment-effect estimand | 其他结果 |
|---|---|---|
| Binary | Risk difference（治疗组概率 − 对照组概率） | 各组概率；模型可能使用 log odds ratio。 |
| Continuous | Mean difference（治疗组均值 − 对照组均值） | 各组均值。 |
| Survival | 到预先指定的时间 $`t^*`$ 的 RMST difference（治疗组 − 对照组） | 到该时间的 survival probability、survival difference，以及适用时的 HR 或 log HR。 |

结果应明确方向（例如 binary response 与不良事件的有利方向不同）及不确定性。HR 是否为协变量调整后的 conditional HR、是否基于 PH 假设以及是否与 RMST 来自同一模型，要分别说明。不同借用机制可以使用同一个结局模型；同一个借用机制也可以有多个模型版本。比较方法时应尽可能统一 estimand、目标人群、时间范围和判断方向，并明确不同 likelihood、prior、PH 假设或标准化方式带来的区别。Bayesian credible interval 与 frequentist confidence interval、posterior probability 与 p-value 分开标注，不能等同解释。

### 1.3 区分 population heterogeneity 和 outcome discrepancy

令 $`S\in\{C,H\}`$ 表示 concurrent control 或 external control，$`X`$ 为协变量，$`Y`$ 为对照结局（survival 时指潜在事件时间；实际观测还受到 censoring 的影响）。在有可比协变量的概念模型中：

| 术语 | 统计含义 |
|---|---|
| Covariate distribution shift（协变量分布变化） | $`P_C(X)\ne P_H(X)`$。例如外部患者年龄或 ECOG status 的分布不同。这里指协变量分布差异，不额外假定条件结局分布不变。 |
| Conditional outcome distribution shift（条件结局分布变化） | $`P_C(Y\mid X)\ne P_H(Y\mid X)`$，例如具有相同测量协变量的患者，对照结局分布仍然不同。 |
| Marginal outcome distribution shift（边际结局分布变化） | $`P_C(Y)\ne P_H(Y)`$，不对协变量条件化或标准化时，两个对照人群的总体结局分布不同。 |

边际结局分布由协变量分布和条件结局分布共同决定，即 $`P_S(Y\in A)=\int P_S(Y\in A\mid X=x)\,dP_S(x)`$。因此，不调整协变量时观察到的结局差异可能来自上述任一来源或两者共同作用，也可能出现相互抵消。没有足够数据、共同支持（overlap）和模型假设，不能保证识别两种来源。

**Discrepancy（差异度）不是 shift（分布差异）本身。** 方法通常比较某个参数、统计量、预测分布或有临床意义的结局量，而不是整个结局分布：

- **Marginal outcome discrepancy（边际结局差异度）**：不进行协变量调整时，针对两个对照人群计算的结局差异，例如 response rate 的差、mean difference、log HR 或 RMST difference。
- **Residual outcome discrepancy（调整后剩余结局差异度）**：按某个明确的协变量调整程序将结局置于可比目标人群后，仍观察到的差异。例如 BASIS 的 population-adjusted external 与 concurrent control 的 RMST 差。这个量依赖调整方法、目标人群与 estimand，并不等同于整个 conditional outcome distribution shift，也不能保证排除未测量混杂。
- **Covariate imbalance / similarity（协变量不平衡/相似度）**：例如 standardized mean difference 或 propensity-score overlap，是测量协变量差异的诊断量；本身不等于结局已调整。

有协变量数据不代表一定要用，也不代表有差异就一定要或能够借用。

### 1.4 四类借用策略（原甲、乙、丙、丁）

四类表示 **协变量和结局信息如何用于调整与借用决策**，而不是数据中存在四种不同的 shift。四类方法最后都需要结局数据做推断；“是否 outcome-adaptive”特指借用机制是否随观察到的结局相容性改变。

| 类别 | 建议名称 | 是否进行协变量调整 | 借用决策的依据 |
|---|---|---|---|
| A（甲） | Marginal outcome-adaptive borrowing（基于边际结局相容性的动态借用） | 否 | 未经调整的对照结局相容性。 |
| B（乙） | Covariate-based borrowing（基于协变量的借用） | 是 | 协变量相似度/重叠度及预先指定的借用上限等；不根据观察到的结局相容性再打折。 |
| C（丙） | Covariate-adjusted outcome-adaptive borrowing（协变量调整后的结局自适应借用） | 是 | 考虑协变量后的结局相容性：可先调整后比较，也可在条件结局模型中联合估计或按个体的预测相容性选择/加权。 |
| D（丁） | Covariate-informed outcome-adaptive borrowing（协变量信息辅助的结局自适应借用） | 否；协变量仅用于借用决策 | 协变量相似度影响初始借用意愿，再根据未经调整的对照结局相容性更新。 |

A、C、D 属于 outcome-adaptive borrowing 的不同策略；B 可以随观察到的协变量分布分配借用，但不属于结局自适应打折的动态借用。分类不意味着 C 类一定消除了协变量分布差异，不代表所有 C 类使用显式的两阶段调整或可识别的 residual discrepancy。例如，一个带共同协变量斜率的 NPP 或 commensurate regression 是 C 类，但保护的参数、共同斜率等假设应单独报告。BASIS、PS-SAM 是先调整后评估相容性的例子。

从方法定义判断类别：
1. 不使用协变量且根据边际结局相容性调整借用 → A。
2. 使用协变量调整结局，人为给定的借用数量或协变量重叠等决定借用，不再看结局相容性 → B。
3. 使用协变量调整，同时根据考虑协变量后的结局相容性决定借用 → C。
4. 使用协变量信息来设置/更新借用意愿，但不调整结局到共同人群 → D。

一个方法家族可以有不同变体，如未调整的 NPP（A）和带协变量的 NPP（C）。具体分类、数据要求和模型见第 3–4 节。

**Reference methods（参照方法）**：No borrowing、Full pooling、Fixed power prior（固定折扣）。在同一 outcome model 和 prior 的实现下可用 $`a_0=0`$、$`a_0=1`$ 或用户指定的值来表示。这些方法的借用程度不是由观察到的协变量或结局相容性来决定，因此不属于 A–D；带不带协变量都是参照方法。No borrowing 只需要当前试验的数据，不应要求任何外部数据。调整参照方法与借用方法比较时应尽可能采用相同的 estimand 和可比较的模型。

注意：Robust MAP 的 prior mixture probability 虽预先指定，但观察 current control 后 posterior mixture probability 会变化，属于 outcome-adaptive borrowing，不同于固定的 likelihood discount。

### 1.5 借用诊断量（borrowing diagnostics）

不要将不同方法的参数统一解释为“借了多少人”。下文用 borrowing diagnostics 统称借用相关的参数、权重、诊断量：

| 诊断量 | 例子 | 解释 |
|---|---|---|
| Likelihood discounting parameter | Fixed/NPP 的 $`a_0`$、Discount prior 的 $`\alpha`$ | 对外部 likelihood 的折扣；在某些模型下可以用折扣乘以外部人数作为加权信息量，但不等于普遍定义的 ESS。 |
| Mixture probability | Robust MAP、SAM、EXNEX、LEAP | 先验/后验混合或可交换概率；不是直接借用的外部人数比例。 |
| Commensurability parameter | Commensurate prior 的 precision $`\tau`$ | 控制参数相似性的程度，不直接换算成病人数。 |
| Allocated / selected patients or weights | PS 方法的 $`A`$、srEC 的选中人数、case weights | 方法规定的分配或选中数量、实际权重等；需区分目标值和实际值。 |
| Effective sample size（ESS）/ Effective number of events（ENE） | Prior ESS（ELIR、moment、Morita 等）、posterior ENE、Kish ESS | 明确计算定义、单位、prior/posterior 以及参照；ESS、ENE 和加权/选中人数不是可互换的量。 |

第 4 节保留各实现实际输出的量及原文或软件中的名称；如果某方法把 weighted sample size 称为 prior ESS，结果页应注明其定义而不将其与其他 ESS 自动等同。

## 2. 数据结构与可用性

### 2.1 数据术语与数据来源

IPD（individual patient data，个体患者数据）指数据粒度，不保证数据包含结局和协变量两者。因此，不能用 IPD 单独表示“有个体结局”、也不能仅凭有 IPD 判断能否调整。对 current 和每一个 external source 分别记录以下两个数据组成：

| 数据组成 | 个体层（individual-level） | 汇总层（aggregate-level） | 不可用 |
|---|---|---|---|
| Outcome data（结局数据） | 个体结局数据：每位患者的结局（survival 为观测时间及 event indicator）。 | 汇总结局数据：与 endpoint、模型及分析所需统计量相匹配的 outcome summaries。 | 外部结局不可用则不能据该来源借用结局信息；当前试验缺少必要结局则无法进行本文分析。 |
| Covariate data（协变量数据） | 个体协变量数据：每位患者的 baseline covariates。 | 汇总协变量数据：分组或研究层面的均值、SD、比例等；具体方法还可能需要 joint moments 或 covariance matrix。 | 协变量数据不可用。 |

下文用“个体结局”“个体协变量”“汇总结局”“汇总协变量”作上述术语的简称。**个体结局 + 个体协变量必须可按患者关联**，才能用于需要 joint patient-level records 的 regression、PS、doubly robust 等方法。个体结局和协变量数据如果不能逐人关联，不应被当作带协变量的个体数据。可在统计方法允许时将其汇总使用。论文中的 Table 1 只是汇总协变量的一种报告形式，并非数据类型的名称；一般的 Table 1 不一定包含协方差矩阵。

还需区分数据来源/生成方式和数据粒度：

- 原始个体结局数据（original individual-level outcome data）与由公开 Kaplan–Meier 曲线等重建的个体结局数据（reconstructed survival data）在来源、可用信息和误差上不同。重建的 time/event 可以用于接受该格式的方法，但不是原始患者记录，且通常不包括可关联的个体协变量。平台当前没有内置 KM 重建功能（第 7 节）。
- 汇总结局与汇总协变量应记录各自对应的 study/arm、样本量、定义、单位以及可比性；多来源时按方法记录来源并区分是否合并。
- 汇总数据不能被人为扩展成假的个体记录以满足必须使用个体数据的算法。Survival 的区间事件数和总风险暴露时间属于汇总结局数据；只有 median survival、HR 等不足以得到这些统计量。

**主要 endpoint 的数据定义：**

| | 个体结局数据 | 汇总结局数据（本文件使用的模型） |
|---|---|---|
| Binary | 每位患者的 binary response/outcome（0/1） | 各 arm 或 study 的 $`n`$ 和 $`y`$（outcome = 1 的人数）；仅 response rate 不够。 |
| Continuous | 每位患者的数值结局 | 各 arm 或 study 的 $`n`$、mean、SD（明确 SD 定义）；有时可用 SE 换算。 |
| Survival | 每位患者的观测 time、event indicator | 各 arm 或 study 在共同预设时间切点下每段的 event count $`r_k`$ 和 total at-risk exposure $`E_k`$（如 person-months）；不是一般的 survival curve summary。 |

汇总协变量因方法而异：BASIS 需要均值/比例且协变量可在 current 中计算，CARB 还需要 SMD 所需的离散程度，Entropy balancing 的借用决策还需要汇总协变量与汇总结局的联合协方差信息。可用个体协变量并不意味着必须调整；只使用汇总结局的方法仍可由个体结局先计算相应统计量。

### 2.2 本版主要数据组合（保留原编号①–⑩）

下面为当前文档重点讨论的组合，不是所有 individual/aggregate 交叉组合的全集。横纵方向均按实际可用的数据组成定义；“仅个体结局”或“仅汇总结局”表示用于该组合的资料不含协变量，实际有协变量时也可以选择忽略并按相应的不调整组合分析。两个来源同时有个体结局及个体协变量时，默认已按患者关联。多项 external study 可能有不同数据组成，方法是否可以同时使用不同结构另行检查（第 4、6 节）。

| Current trial（行） / External control（列） | 个体结局 + 个体协变量 | 仅个体结局 | 仅汇总结局 | 汇总结局 + 汇总协变量 |
|---|---|---|---|---|
| 个体结局 + 个体协变量 | ① | ② | ③ | ⑩ |
| 仅个体结局 | ④ | ⑤ | ⑥ | 按⑥（如果使用汇总协变量则需另行判断） |
| 仅汇总结局 | ⑦ | ⑧ | ⑨ | 按⑨（如果使用汇总协变量则需另行判断） |

- 有个体结局可计算汇总结局；有个体协变量可计算汇总协变量。情况①可导出情况⑩所需的统计量，满足额外方法要求时也可用⑩的方法。
- 当前试验只有汇总结局时，仍可能有汇总协变量（例如 current 与 external 都有汇总结局和协变量均值、SD/比例）。CARB 在统计上可以利用这类信息，不要求 current 有个体结局；但这一扩展组合不在原①–⑩编号内，CARB 也尚未实现。不能因表中没有对应格子就宣称所有方法统计上不适用。
- 当前有个体协变量、外部有汇总协变量时，可用候选的 aggregate-covariate 方法，如 BASIS；普通的个体水平 regression/PS 调整不能仅凭外部协变量均值直接执行。
- 情况⑩不使用汇总协变量时按③选择 A 类方法；不使用 covariates 并不意味着这些信息不存在。
- ①–⑨的 binary、continuous A 类方法原则上可使用充分的汇总结局数据。Survival 当前接口只接受 current 个体结局数据，故 ⑦–⑨ 的 survival 本版暂不支持；并非这些模型统计上都不能用汇总结局。
- Survival 的③、⑥（以及不使用汇总协变量的⑩）：EXNEX、NPP、Commensurate、SAM、Discount prior 和相关 reference engines 可用区间 events/exposure，但现有上传界面尚未接入外部汇总 survival 数据。Tan two-step 与 Elastic prior 需要两边个体 survival 结局。BASIS 还需要第 4.23 节列出的协变量信息。
- Binary/continuous 一边个体、一边汇总（③、⑥、⑦、⑧），现有上传方式要求把个体结局先汇总后上传；这是界面实现限制，不是统计上的数据要求（第 6 节）。
- 当前试验单独做 covariate-adjusted No borrowing 只依赖 current 的个体结局与个体协变量，即使外部协变量或外部数据本身未提供也应统计上可用；现有实现限制见第 4.1 与第 6 节。

具体各 endpoint/方法的组合与状态见第 3 节。

### 2.3 何时汇总结局数据足够（相对于特定模型及借用机制）

**关键点**：不使用个体协变量时，多数 A 类方法及相应的 reference methods 可以用汇总结局数据实现。对于特定 likelihood，充分统计量保留了该模型所需要的结局似然信息，但充分性依赖所选择的模型；还要检查借用诊断量或检验是否需要额外信息。例如 Cox 与 log-rank 依赖事件时间和风险集。不能将“只看边际结局”作为任何方法都只需汇总数据的充分条件。

**例子**：current control 40 人，12 个 events；external control 100 人，45 个 events。在不使用协变量的这些 binary 模型中，把 40 个病人里谁的 outcome 为 1 换一换，只要还是 12 个，likelihood 及对应汇总数据算法不变。所以知道 12/40 和 45/100 就够了。Treatment arm 也一样，只要 n 和 events。

**公式**：把每个病人的 likelihood 乘起来，只剩总数。下面写的是取 $`a_0`$ 次方的 external；current 就是 $`a_0=1`$ 。

| | 每个病人的 likelihood 乘起来 | 只用到 |
|---|---|---|
| Binary | $`\prod_i\big[p^{y_i}(1-p)^{1-y_i}\big]^{a_0}=p^{a_0y}(1-p)^{a_0(n-y)}`$ | 人数 $`n`$ 、events $`y`$ |
| Continuous（normal model） | $`\prod_i\big[N(y_i\mid\mu,\sigma^2)\big]^{a_0}=\Big[(2\pi\sigma^2)^{-n/2}\exp\Big(-\dfrac{(n-1)s^2+n(\bar y-\mu)^2}{2\sigma^2}\Big)\Big]^{a_0}`$ | 人数 $`n`$ 、mean $`\bar y`$ 、SD $`s`$ |
| Survival（每段时间内 hazard 不变） | $`\prod_k\lambda_k^{a_0r_k}e^{-a_0\lambda_kE_k}`$ | 每段的 events $`r_k`$ 、exposure $`E_k`$ |

**Binary 和 continuous 的 10 个方法，逐个看**：各个方法的 model 不一样，但下列方法的不调整版本可根据这些 outcome summaries 进行推断；不同计算实现仍可能使用不同 prior 或 variance 假设，故不保证给出相同 posterior。下表写的是决定借多少的那一步：

| 方法 | 决定借多少时算什么 | Binary 用到 | Continuous 用到 |
|---|---|---|---|
| NPP | $`a_0`$ 的 posterior。归一化常数 $`C(a_0)`$ 是上面的式子乘 prior 再积分，也只用到这些数 | 两边的 n、events | 两边的 n、mean、SD |
| Commensurate | $`\tau`$ 的 posterior：两边 control 的 log odds 或 mean 差多少 | 两边的 n、events | 两边的 n、mean、SD |
| Robust MAP | 在 external 部分和 vague 部分下，看到 current control 数据的概率（continuous 是 density）各是多少 | 两边的 n、events | 两边的 n、mean、SD |
| SAM | 比较两个 likelihood：current control 和 external 一样，还是高或低了 $`\delta`$ （两个方向取更像的那个） | 两边的 n、events | 两边的 n、mean、SD |
| Discount prior | 两边 control 各自的 posterior，算出一边比另一边低的概率，再换成 two-sided 的 $`\hat p`$ | 两边的 n、events | 两边的 n、mean、SD |
| Test-then-pool | 检验两边 control 有没有差异 | 2×2 表（Fisher exact test） | 两边的 n、mean、SD（z-test） |
| Elastic prior | 两边差异的统计量 $`T`$ | 2×2 表（chi-square） | 两边的 n、mean、SD（t 统计量） |
| EB power prior | 两边 mean 的差和各自的 standard error | 不做 binary | 两边的 n、mean、SD |
| EB-rMAP | 按 prior 预测，current control 的结果这么高或这么低的概率（two-sided p 值） | 两边的 n、events | 两边的 n、mean、SD |
| PIP | 按 prior 预测，和 current control 的结果一样少见或更少见的概率（p 值） | 两边的 n、events | 两边的 n、mean、SD |

有几个 external study 时，每个 study 各要一组这样的数（Elastic prior 只收一个 study）。Reference methods（No borrowing、Full pooling、Fixed power prior）也一样：likelihood 是上面的式子， $`a_0`$ 是 0、1 或用户填的数。

**Survival**：EXNEX、NPP、Commensurate、SAM、Discount prior 都假设每段时间内 hazard 不变（SAM 是整段 follow-up 一个 hazard），所以 external 有每段的 events 和 exposure 就够。Tan two-step 用 Cox，Elastic prior 用 log-rank，要比较每个 event 发生时还有谁在随访，所以要 个体结局数据。

**什么时候不行**：当协变量进入患者层 likelihood、PS 或个体相容性评估时，仅汇总结局不能提供结局与协变量的联合信息。带协变量的 NPP、Commensurate、Robust MAP 以及 B、C 类中依赖个体 [PS]、[regression] 或 [doubly robust] 的方法，通常需要可按患者关联的个体结局与个体协变量；BASIS 等使用 external 汇总协变量的校准方法例外。

**程序怎么算**（不使用协变量、采用汇总结局数据时）：

- Robust MAP、SAM、Discount prior、Test-then-pool、Elastic prior、EB power prior、EB-rMAP、PIP：直接用 n 和 events，或 n、mean、SD。Survival 的 EXNEX、SAM、Discount prior 直接用 events 和 exposure。
- NPP、Commensurate 和三个 reference methods：也直接用 n 和 events，或 n、mean、SD（survival 用 events 和 exposure），不把汇总结局扩展成个体记录。本平台的这些 hdbayes 或 psborrow2 接口使用个体结局记录（调整时还需可关联的个体协变量），否则使用第 4 节所述汇总数据引擎。结果页应说明实际使用哪一种实现。

**实现差异**：第 4.1、4.2、4.3、4.9 节同时描述个体结局和汇总结局两种实现。不使用协变量时，在同一模型与 prior 下应保持推断一致；目前两种实现的 prior、variance 处理、多个来源的权重规则和（部分 survival 方法的）PH 假设并不完全相同，因此不能把不同输入格式导致的差异简单归因于信息损失。需在结果中标明实际实现并作为发布前验证项。

## 3. 方法适用性与选择流程

### 3.1 Endpoint × 借用策略的方法目录

以下为目前讨论的 method families 及变体，并非最终 minimum release 清单。未另标的方法在原实现记录中已有 main 上的引擎（“已实现”），但并不表示下表对应的所有数据组合均已能端到端运行。参照方法 No borrowing、Full pooling、Fixed power prior 不属于 A–D；三个 endpoint 都有相应实现。

对协变量调整方式的标注：
- **[regression]**：协变量进入 outcome model，在所指定的假设下调整 population differences；注意哪些参数在来源之间共用、哪些允许不一致。
- **[PS]**：通过 propensity score 分层、加权或 matching；这些方法的 outcome model 不直接包含原始协变量。
- **[calibration]**：采用校准权重匹配协变量汇总信息；BASIS 与 Entropy balancing 不必有 external 个体协变量。
- **[doubly robust]**：结合结局回归与基于 PS 或校准的修正（AIPW 类）；consistency 保证依赖各自假设，不能直接从论文扩展到不同的软件实现。

| Endpoint | 借用策略 | 方法 / 变体 |
|---|---|---|
| Binary | A | Robust MAP、SAM、Discount prior、Test-then-pool、Commensurate、NPP、EB-rMAP、Elastic prior、PIP（在做） |
| Binary | B | PSCL [PS]、PS power prior [PS] |
| Binary | C | Commensurate [regression]、NPP [regression]、Robust MAP [regression]、LEAP [regression]、PS-SAM [PS]、PS commensurate [PS]、Entropy balancing（候选） [calibration] |
| Binary | D | CARB（候选） |
| Continuous | A | Robust MAP、SAM、Discount prior、Test-then-pool、Commensurate、NPP、EB-rMAP、Elastic prior、EB power prior、PIP（在做） |
| Continuous | B | PSCL [PS]、PS power prior [PS] |
| Continuous | C | Commensurate [regression]、NPP [regression]、Robust MAP [regression]、LEAP [regression]、PS-SAM [PS]、srEC [doubly robust]、Case-weighted power prior [regression]、Entropy balancing（候选） [calibration] |
| Continuous | D | CARB（候选） |
| Survival | A | EXNEX、NPP、Commensurate、SAM、Discount prior、Tan two-step、Elastic prior |
| Survival | B | PS-stratified KM [PS] |
| Survival | C | NPP [regression]、Case-weighted power prior [regression]、PS commensurate [PS]、srEC [doubly robust]、BASIS（候选） [calibration] |
| Survival | D | 没有 |

每个 endpoint 的 A、B、C 都已有计算引擎，但 D 目前只有 CARB（binary/continuous）的候选方案，survival 没有该类方法。本版是否承诺支持 D 仍需决定。具体能否运行还受个体数据关联、来源数、PS overlap、每层样本量、随访时间、事件与 exposure 等限制；详细要求见第 4 节。

### 3.2 方法 / 变体的数据适用性矩阵

下表列出第 2 节编号所对应的数据组合下的方法适用性（包括已实现和候选的方案），不代表软件上传界面已支持。
- ①–⑨ 表示 binary/continuous 的不调整版本可使用相应的个体或汇总结局数据；不使用汇总协变量的⑩按③。
- ①–⑥ 是本版 current survival 有个体结局的组合；⑦–⑨ 暂不支持 survival；③、⑥ 及不使用汇总协变量的⑩的 external survival 汇总结局上传仍待接入。
- ①、②、④、⑤ 表示两边都具有个体结局数据；需要两边可关联的个体协变量的方法在这些组合中只能使用①。
- ① 可派生⑩的汇总结局与汇总协变量，满足其他要求时也可应用⑩的候选方法。
- ⑩ 以 current 个体结局与协变量、external 汇总结局与协变量为主；其中 Entropy balancing 另外要求联合协方差信息，CARB 统计上也允许 current 只有所需汇总信息（未单独编号，尚未实现）。
- “—”表示目前未纳入该 endpoint 的方法实现/方案；方法还需满足第 4 节的专有条件。
- No borrowing 可独立于 external 运行；其调整版在②、③、⑩原则上可运行，实际接口目前仍受第 6 节限制。

| 方法 / 变体 | 借用策略 | 协变量使用方式 | 借用机制的依据 | Binary：适用情形 | Continuous：适用情形 | Survival：适用情形 | 详见 |
|---|---|---|---|---|---|---|---|
| No borrowing，不看 covariates | Reference | 不使用 | 固定：不借 | ①–⑨、⑩；无须 external | ①–⑨、⑩；无须 external | ①–⑥、⑩；无须 external | 4.1 |
| No borrowing，调整 covariates | Reference | [regression] | 固定：不借 | ①、②、③、⑩；无须 external | ①、②、③、⑩；无须 external | ①、②、③、⑩；无须 external | 4.1 |
| Full pooling，不看 covariates | Reference | 不看 | 固定：全借 | ①–⑨ | ①–⑨ | ①–⑥ | 4.1 |
| Full pooling，调整 covariates | Reference | [regression] | 固定：全借 | ① | ① | ① | 4.1 |
| Fixed power prior，不看 covariates | Reference | 不看 | 固定： $`a_0`$ 由用户填 | ①–⑨ | ①–⑨ | ①–⑥ | 4.2 |
| Fixed power prior，调整 covariates | Reference | [regression] | 固定： $`a_0`$ 由用户填 | ① | ① | ① | 4.2 |
| NPP，不看 covariates | A | 不看 | 边际结局相容性： $`a_0`$ 和数据一起估，两边 outcome 越不像， $`a_0`$ 一般越小 | ①–⑨ | ①–⑨ | ①–⑥ | 4.3 |
| NPP，调整 covariates | C | [regression] | 条件结局模型：在共同回归结构下根据数据估计 $`a_0`$；不要求显式计算调整后的边际差异 | ① | ① | ① | 4.3 |
| Robust MAP，不看 covariates | A | 不看 | 边际结局相容性：两边 outcome 冲突时，posterior 里 vague 部分的权重变大 | ①–⑨ | ①–⑨ | — | 4.4 |
| Robust MAP，调整 covariates | C | [regression] | 条件结局模型：根据各混合成分的相容性更新权重；单一 external 来源的实现只对 intercept 提供 robust 保护 | ① | ① | — | 4.4 |
| EXNEX | A | 不看 | 边际结局相容性：每段时间各比 hazard，每段一个开关 | — | — | ①–⑥ | 4.5 |
| SAM | A | 不看 | 边际结局相容性：比较 current control "等于 external 的中心"和"差 $`\delta`$ "的 likelihood | ①–⑨ | ①–⑨ | ①–⑥ | 4.6 |
| Discount prior | A | 不看 | 边际结局相容性：比两边的 posterior，得到一个 tail probability $`\hat p`$ ，换成权重 $`\alpha`$ | ①–⑨ | ①–⑨ | ①–⑥ | 4.7 |
| Test-then-pool | A | 不看 | 边际结局相容性：检验两边 outcome 有没有差异，只有全借和不借 | ①–⑨ | ①–⑨ | — | 4.8 |
| Commensurate，不看 covariates | A | 不看 | 边际结局相容性： $`\tau`$ 和数据一起估，两边 control 越像， $`\tau`$ 越大 | ①–⑨ | ①–⑨ | ①–⑥ | 4.9 |
| Commensurate，调整 covariates | C | [regression] | 条件结局模型：估计 $`\tau`$ 以控制不同来源的 control intercept 相似程度，协变量斜率共用 | ① | ① | — | 4.9 |
| EB power prior | A | 不看 | 边际结局相容性：取让 current control 的 marginal likelihood 最大的权重 $`\hat\delta`$ | — | ①–⑨ | — | 4.10 |
| EB-rMAP | A | 不看 | 边际结局相容性：按 current control 的 prior predictive p 值选 vague 部分的权重 | ①–⑨ | ①–⑨ | — | 4.11 |
| Elastic prior | A | 不看 | 边际结局相容性：差异统计量 $`T`$ 超过门槛就不借，否则全借 | ①–⑨ | ①–⑨ | ①、②、④、⑤ | 4.12 |
| PIP（在做） | A | 不看 | 边际结局相容性：按 current control 的 prior predictive p 值选 weak 部分的权重 | ①–⑨ | ①–⑨ | — | 4.13 |
| PSCL | B | [PS] | 不看 outcome：用户填最多借几个人（ $`A`$ ），再按每层 PS 的重叠程度分到各层 | ① | ① | — | 4.14 |
| PS power prior | B | [PS] | 不看 outcome：用户填最多借几个人（ $`A`$ ），再按每层 PS 的重叠程度分到各层 | ① | ① | — | 4.15 |
| PS-SAM | C | [PS] | 调整后结局相容性：先用 PS 给 external 加权，再用 SAM 比加权以后的差 | ① | ① | — | 4.16 |
| PS-stratified KM | B | [PS] | 不看 outcome：用户填最多借几个人（ $`A`$ ），再按每层 PS 的重叠程度分到各层 | — | — | ① | 4.17 |
| PS commensurate | C | [PS] | 调整后结局相容性：先用 PS 加权或 matching，再用 commensurate prior 比剩下的差 | ① | — | ① | 4.18 |
| srEC | C | [doubly robust] | 个体结局相容性：按病人看，每个 external control 估一个调整 covariates 以后的 bias，只借 bias 压到 0 的人 | — | ① | ① | 4.19 |
| Case-weighted power prior | C | [regression] | 个体结局相容性：按病人看，他的 outcome 在按 covariates 预测的分布里反不反常，越反常权重越小（survival 是每人每段时间一个权重） | — | ① | ① | 4.20 |
| Tan two-step | A | 不看 | 边际结局相容性：external 对 trial control 的 log HR 离 0 越远，共用的权重越小 | — | — | ①、②、④、⑤ | 4.21 |
| LEAP | C | [regression] | 条件结局模型：给定 covariates 以后，估 external 里和 current 同一类的人占多少（ $`\gamma`$ ） | ① | ① | — | 4.22 |
| BASIS（候选） | C | [calibration] | 调整后结局相容性：external 的 hazard 调到 current 人群以后，两边 control 的 RMST 差多少 | — | — | ⑩ | 4.23 |
| CARB（候选） | D | 只用来定一开始愿意借多少 | 协变量相似度和边际结局相容性：covariates 差得越多，一开始借的概率越小；再用没调整的 outcome 更新这个概率 | ⑩ | ⑩ | — | 4.24 |
| Entropy balancing（候选） | C | [calibration]，再加 linear regression | 调整后结局相容性：调整后的估计和 current 的平均值差得多，MSE 就大；MSE 不比只用 current 大才借 | ⑩ | ⑩ | — | 4.25 |

### 3.3 从头到尾的流程

1. 定义当前试验、external control 来源、endpoint、分析人群和主要 estimand（包括方向；survival 需要时间范围）。
2. 上传/录入 current 及 external（若借用）数据，分别识别 outcome 与 covariate 的粒度、来源及可关联性。
3. 按固定规则判断统计上适用的候选方法，以及当前计算引擎和平台是否支持。允许用户选择是否调整 covariates；根据 A–D 策略及 reference methods 进一步筛选，明确不可选的原因（缺数据、缺 overlap、研究数不足、随访不够、引擎未接入、尚未实现等）。
4. 选择需要比较的方法，明确实际 outcome model、prior/参数、借用规则及 estimand，完成数据与参数检查。
5. 调用确定的统计引擎运行，输出效应估计、不确定性、方法特有 borrowing diagnostics、模型假设、计算诊断以及参照方法结果。比较前核对 estimand、模型与输入数据的一致性。

适用性规则、统计计算、判断结果均由程序及明确的统计规则决定，不由 LLM 生成。LLM 如需参与解释，应基于真实的结构化结果和方法说明。

## 4. 各方法及实现变体的详细规格

本节保留原方法编号与详细统计规格。表中“个体结局及个体协变量”均指可按患者关联的数据；单写“个体结局数据”不要求 covariates。状态及适用性按第 0、2、3 节分别理解。本节的 numerical defaults、模型、prior、算法和代码链接除文字澄清外沿用现有实现记录，不代表对原论文或引擎的重新审查。

**记号**： $`n_T, n_C`$ 是 current treatment、current control 的人数， $`n_H`$ 是 external control 的人数； $`y`$ 是 binary 中 outcome = 1 的人数； $`\bar y`$ 、 $`s`$ 是 mean 和 SD； $`r_k, E_k`$ 是第 $`k`$ 段的 events 和 exposure； $`z`$ 是 treatment（0/1）， $`x`$ 是 covariates。

**主要输出（estimand 和诊断量）**：没有特别说明时，binary 报 treatment 减 control 的 risk difference，continuous 报 mean difference。Survival 都报 RMST difference（到 $`t^*`$ ）；另外报不报 log HR、每个 arm 在 $`t^*`$ 时的 survival，HR 有没有调整 covariates，各节分别写明。 同名的结果不一定基于相同模型或标准化方式，参见第 1.2 节。

**Package**：hdbayes 0.2.0、psborrow2 0.0.5.1、RBesT、SAMprior 3.0.0、psrwe 3.2-2、SelectiveIntegrative 2.0.1。hdbayes、psborrow2 要 CmdStan；psrwe 的 power prior 用它自带编译好的 Stan model；EXNEX 要 JAGS。

**术语**：个体结局和协变量数据的定义见第 2 节；RMST 是到 $`t^*`$ 为止的平均生存时间， $`\int_0^{t^*}S(u)\,du`$ ，piecewise exponential 下 $`S(t)=\exp[-\sum_k \lambda_k\,(\text{第 }k\text{ 段落在 }[0,t]\text{ 里的长度})]`$ ； $`t^*`$ 是报告结果的时间点，默认取两个 current arm 里较短的最长随访，不超过最后一个时间切点（PS-stratified KM 叫它 $`\tau`$ ，必须填）；PH 是 proportional hazards，HR 不随时间变；PS 是 propensity score；prior ESS 是 prior 相当于多少个病人（survival 有的方法是多少个 events）。其他地方的 $`\tau`$ 是 commensurate 的 precision 或 MAP 的 between-study SD，各节写明。

### 4.1 No borrowing 和 Full pooling（reference methods）

这两个名字本身不说明 model，所以写明：使用 hdbayes 个体结局接口且给定相同模型及 prior 时，它们和 fixed power prior 属于同一模型，No borrowing 不放 external，Full pooling 把 external control 的 likelihood 全部放进去（ $`a_0=1`$ ）。数据有 covariates 时，用户决定看不看 covariates：要看就用带 covariates 的 regression 调整，不看就是去掉 covariates 的同一个 regression。所以 No borrowing 也可以调整 covariates：只用 current trial 两个 arm 的病人，不放 external，做带 covariates 的 regression。统计上调整版 No borrowing 只需要 current 的可关联个体结局及个体协变量，外部数据本身也不是必需的。目前界面/接口仍一般要求 external 有相同协变量，survival 的情况③存在引擎例外，见第 6 节。

| | Binary | Continuous | Survival |
|---|---|---|---|
| 实现状态 | 已实现 | 已实现 | 已实现 |
| 借用策略 | Reference method，固定借用，不由观察到的相容性决定 | 同左 | 同左 |
| 适用的数据情况（第 2 节；统计要求与界面限制分开） | No borrowing：仅需 current 数据；不调整时①–⑨、⑩，调整时①、②、③、⑩（界面限制见第 6 节）<br>Full pooling：不调整时①–⑨（⑩按③），调整时① | 同左 | No borrowing：仅需 current 个体结局；调整时另需 current 个体协变量（①、②、③、⑩；界面限制见第 6 节）<br>Full pooling：不调整时①–⑥（⑩按③），调整时① |
| 用什么算 | hdbayes 0.2.0：No borrowing 用 `glm.post`，Full pooling 用 `glm.pp` 取 $`a_0=1`$ ；要 CmdStan | 同左 | hdbayes 0.2.0：`pwe.post`、`pwe.pp` 取 $`a_0=1`$ |
| 代码 | [35_engine_power_prior_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_hdbayes.R)；只有汇总结局数据时：[10_engine_pp_fixed.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/10_engine_pp_fixed.R) | [35_engine_power_prior_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_hdbayes.R)；只有汇总结局数据时：[22_engines_continuous.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/22_engines_continuous.R) | [35_engine_power_prior_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_survival.R)；只有汇总结局数据时：[25_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/25_survival.R) |
| 结局模型与借用机制 | 每个病人一行： $`y_i\sim\text{Bernoulli}(p_i)`$ ， $`\mathrm{logit}\,p_i=\alpha+\gamma z_i+x_i^\top\beta`$ 。No borrowing 只放 current 的病人；Full pooling 再放 external control 的病人（ $`z_i=0`$ ），和 current 共用 $`\alpha`$ 、 $`\beta`$ ，likelihood 不打折 | $`y_i\sim N(\alpha+\gamma z_i+x_i^\top\beta,\ \sigma^2)`$ ，所有人共用一个 $`\sigma^2`$ ，一起估；external 同左 | 时间按上传数据里的切点 $`0=b_0\lt \dots\lt b_K`$ 分段， $`b_K`$ 以后算 censored；第 $`k`$ 段 $`h_i(t)=\lambda_k\exp(\gamma z_i+x_i^\top\beta)`$ （PH）；censoring 和 outcome 独立；Full pooling 时 external control 和 current control 共用 $`\lambda_k`$ |
| Prior（默认） | $`\alpha\sim N(0,1.8^2)`$ ，在 control rate 上接近 Beta(1,1)； $`\gamma\sim N(0,10^2)`$ ； $`\beta\sim N(0,10^2)`$ | $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD： $`\alpha\sim N(0,(100\sigma_{\text{ref}})^2)`$ ； $`\gamma`$ 、 $`\beta\sim N(0,(10\sigma_{\text{ref}})^2)`$ ； $`\sigma^2\sim`$ half-normal $`(0,(10\sigma_{\text{ref}}^2)^2)`$ | 每段 $`\lambda_k\sim`$ half-normal(0, 10)； $`\gamma`$ （log HR） $`\sim N(0,10^2)`$ ； $`\beta\sim N(0,10^2)`$ |
| 符号 | $`z_i`$ ：treatment 是 1，control 是 0； $`x_i`$ ：covariates，先减平均、除以 SD，所以 $`\alpha`$ 是 covariates 取平均值时 control 的 log odds， $`\beta`$ 的 prior 是按每个 SD 算的；不看 covariates 时没有 $`x_i^\top\beta`$ | 同左； $`\alpha`$ 是 control 的 mean | $`\lambda_k`$ ：control 第 $`k`$ 段的 baseline hazard； $`\gamma`$ ：log HR； $`x_i`$ ：covariates |
| 估计与推断 | 每个 posterior draw 上，把 current 每个病人的 $`z`$ 分别设成 1 和 0 算 $`p`$ ，在 current 全部病人上平均，得到 $`p_T`$ 、 $`p_C`$ 和 risk difference。不看 covariates 时就是 $`\mathrm{logit}^{-1}(\alpha+\gamma)-\mathrm{logit}^{-1}(\alpha)`$ | Mean difference 就是 $`\gamma`$ | Log HR 就是 $`\gamma`$ （调整时是 conditional 的）； $`t^*`$ 时的 survival 和 RMST 用同一组 draws 算，调整时在 current 全部病人上平均 |
| 只有汇总结局数据时 | 不看 covariates，直接算： $`p_C\mid\text{data}\sim\text{Beta}(1+\sum_h a_{0h}y_h+y_C,\ 1+\sum_h a_{0h}(n_h-y_h)+n_C-y_C)`$ 。No borrowing 取 $`a_0=0`$ ，Full pooling 取 $`a_0=1`$ 。Treatment 不借， $`p_T\mid\text{data}\sim\text{Beta}(1+y_T,\ 1+n_T-y_T)`$ 。 $`y`$ 、 $`n`$ ：events 和人数，下标 $`h`$ 是第 $`h`$ 个 study | 不看 covariates，直接算：每个 arm、每个 study 的 SD 当成已知，control mean 的 prior 和各个 $`\bar y`$ 按 precision 加权平均，external 的 precision 乘 $`a_{0h}`$ 。No borrowing 取 $`a_0=0`$ ，Full pooling 取 $`a_0=1`$ | 不看 covariates，直接算：control 每段 $`\lambda_k\sim\text{Gamma}(a+\sum_h a_0 r_{hk}+r_{Ck},\ b+\sum_h a_0 E_{hk}+E_{Ck})`$ ， $`a`$ 、 $`b`$ 是 prior 的参数；treatment 每段的 hazard 自己估，不假设 PH；log HR 另用一个假设 PH 的 model 算。这是 Full pooling，取 $`a_0=1`$ 。 $`r`$ 、 $`E`$ ：每段的 events 和 exposure。No borrowing 只用 current，current 有个体结局数据，所以还是用 hdbayes 算 |
| Current 数据要求 | 每个 arm 的 n 和 events；调整时个体结局及个体协变量 | 每个 arm 的 n、mean、SD；调整时个体结局及个体协变量 | 个体结局数据；调整时需可关联的个体协变量 |
| External 数据要求 | No borrowing 不用；Full pooling：汇总结局数据，调整时个体结局及个体协变量 | 同左 | No borrowing：不需要；Full pooling：每段 events 和 exposure，调整时每个 external study 都要个体结局及个体协变量 |
| 协变量使用方式 | 用户选；调整时 [regression] | 同左 | 同左；调整时 HR 是 conditional 的 |
| 报告结果与借用诊断量 | Risk difference（在 current 全部病人上平均） | Mean difference（ $`\gamma`$ ） | Log HR、RMST difference、每个 arm 在 $`t^*`$ 时的 survival，个体层实现来自同一次 fit；汇总层 Full pooling 的 log HR 来自另一个 PH working model（上面已说明） |

### 4.2 Fixed power prior（reference method）

每个 external study 的 likelihood 取 $`a_{0h}`$ 次方（等于 log-likelihood 乘 $`a_{0h}`$ ）， $`a_{0h}\in[0,1]`$ 由用户事先定，不看两边像不像。我们直接调用 hdbayes 算：binary、continuous 每个 study 各有一个 $`a_{0h}`$ ，和 Ibrahim & Chen (2000) 原文一样；survival 照 hdbayes，几个 study 共用一个 $`a_0`$ 。它是 reference method，带不带 covariates 都是；调整 covariates 时，external 和 current 共用 covariates 的斜率。 $`a_0`$ 必须填，没有默认。

| | Binary | Continuous | Survival |
|---|---|---|---|
| 实现状态 | 已实现 | 已实现 | 已实现 |
| 借用策略 | Reference method，固定借用，不由观察到的相容性决定 | 同左 | 同左 |
| 适用的数据情况（第 2 节） | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① | 不看 covariates 时：情况 ①–⑥；调整 covariates 时：情况 ① |
| 用什么算 | hdbayes 0.2.0 `glm.pp`（logistic），要 CmdStan | hdbayes 0.2.0 `glm.pp`（gaussian），要 CmdStan | hdbayes 0.2.0 `pwe.pp`（Psioda, Soukup & Ibrahim 2018 的 model），要 CmdStan |
| 代码 | [35_engine_power_prior_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_hdbayes.R)；只有汇总结局数据时：[10_engine_pp_fixed.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/10_engine_pp_fixed.R) | [35_engine_power_prior_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_hdbayes.R)；只有汇总结局数据时：[22_engines_continuous.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/22_engines_continuous.R) | [35_engine_power_prior_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_survival.R)；只有汇总结局数据时：[25_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/25_survival.R) |
| 结局模型与借用机制 | 每个病人一行： $`y_i\sim\text{Bernoulli}(p_i)`$ ， $`\mathrm{logit}\,p_i=\alpha+\gamma z_i+x_i^\top\beta`$ 。Posterior $`\propto L_{\text{cur}}(\alpha,\gamma,\beta)\prod_h L_h(\alpha,\beta)^{a_{0h}}\times`$ prior。External 病人都是 control（ $`z_i=0`$ ），和 current 共用 $`\alpha`$ 、 $`\beta`$ ；只有 current 有 treatment，external 通过共用的 $`\alpha`$ 、 $`\beta`$ 间接影响 $`\gamma`$ | 每个病人一行： $`y_i\sim N(\alpha+\gamma z_i+x_i^\top\beta,\ \sigma^2)`$ ，current 和 external 所有人共用一个 $`\sigma^2`$ ，一起估。Posterior $`\propto L_{\text{cur}}\prod_h L_h^{a_{0h}}\times`$ prior。External 病人都是 control，和 current 共用 $`\alpha`$ 、 $`\beta`$ 、 $`\sigma^2`$ | 时间按上传数据里的切点 $`0=b_0\lt \dots\lt b_K`$ 分段， $`b_K`$ 以后算 censored；第 $`k`$ 段 $`h_i(t)=\lambda_k\exp(\gamma z_i+x_i^\top\beta)`$ （PH）；censoring 和 outcome 独立。Posterior $`\propto L_{\text{cur}}\,L_{\text{ext}}^{a_0}\times`$ prior。External 病人都是 control，和 current 共用 $`\lambda_k`$ 、 $`\beta`$ ；只有 current 有 treatment，external 通过共用的 $`\lambda_k`$ 、 $`\beta`$ 间接影响 $`\gamma`$ |
| $`a_0`$ | 必须填，没有默认；一个数用于所有 study，或每个 study 一个；0 就是 No borrowing，1 就是 Full pooling | 必须填，没有默认；一个数用于所有 study，或每个 study 一个；0 就是 No borrowing，1 就是 Full pooling | 必须填，没有默认；所有 study 共用一个 $`a_0`$ ；0 就是 No borrowing，1 就是 Full pooling |
| Prior（默认） | $`\alpha\sim N(0,1.8^2)`$ ，在 control rate 上接近 Beta(1,1)； $`\gamma\sim N(0,10^2)`$ ； $`\beta\sim N(0,10^2)`$ | $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD： $`\alpha\sim N(0,(100\sigma_{\text{ref}})^2)`$ ； $`\gamma`$ 、 $`\beta\sim N(0,(10\sigma_{\text{ref}})^2)`$ ； $`\sigma^2\sim`$ half-normal $`(0,(10\sigma_{\text{ref}}^2)^2)`$ | 每段 $`\lambda_k\sim`$ half-normal(0, 10)； $`\gamma\sim N(0,10^2)`$ ； $`\beta\sim N(0,10^2)`$ |
| 符号 | $`z_i`$ ：treatment 是 1，control 是 0。 $`x_i`$ ：covariates，在 current 和 $`a_{0h}\gt 0`$ 的 study 上减平均、除以 SD，所以 $`\alpha`$ 是 covariates 取平均值时 control 的 log odds， $`\beta`$ 的 prior 按每个 SD 算；不看 covariates 时没有 $`x_i^\top\beta`$ 。 $`L_{\text{cur}}`$ 、 $`L_h`$ ：current、第 $`h`$ 个 external study 的 likelihood | $`z_i`$ 、 $`x_i`$ 、 $`L`$ 的意思和 binary 一样； $`\alpha`$ 是 covariates 取平均值时 control 的 mean； $`\gamma`$ 是 mean difference | $`\lambda_k`$ ：control 第 $`k`$ 段的 baseline hazard； $`\gamma`$ ：log HR； $`x_i`$ ：covariates； $`L_{\text{ext}}`$ ：所有 external 病人合起来的 likelihood |
| 估计与推断 | 每个 posterior draw 上，把 current 每个病人的 $`z`$ 分别设成 1 和 0 算 $`p`$ ，在 current 全部病人上平均，得到 $`p_T`$ 、 $`p_C`$ 和 risk difference。不看 covariates 时就是 $`\mathrm{logit}^{-1}(\alpha+\gamma)-\mathrm{logit}^{-1}(\alpha)`$ | Mean difference 就是 $`\gamma`$ | Log HR 就是 $`\gamma`$ （调整时是 conditional 的）； $`t^*`$ 时的 survival 和 RMST 用同一组 draws 算，调整时在 current 全部病人上平均 |
| 只有汇总结局数据时 | 不看 covariates，直接算： $`p_C\mid\text{data}\sim\text{Beta}(1+\sum_h a_{0h}y_h+y_C,\ 1+\sum_h a_{0h}(n_h-y_h)+n_C-y_C)`$ 。Treatment 不借， $`p_T\mid\text{data}\sim\text{Beta}(1+y_T,\ 1+n_T-y_T)`$ 。 $`y`$ 、 $`n`$ ：events 和人数，下标 $`h`$ 是第 $`h`$ 个 study | 不看 covariates，直接算：每个 arm、每个 study 的 SD 当成已知，control mean 的 prior 和各个 $`\bar y`$ 按 precision 加权平均，external 的 precision 乘 $`a_{0h}`$ | 不看 covariates，直接算：control 每段 $`\lambda_k\sim\text{Gamma}(a+\sum_h a_0 r_{hk}+r_{Ck},\ b+\sum_h a_0 E_{hk}+E_{Ck})`$ ， $`a`$ 、 $`b`$ 是 prior 的参数；treatment 每段的 hazard 自己估，不假设 PH；log HR 另用一个假设 PH 的 model 算。 $`r`$ 、 $`E`$ ：每段的 events 和 exposure |
| Current 数据要求 | 汇总结局数据或个体结局数据 | 同左 | 个体结局数据 |
| External 数据要求 | 汇总结局数据或个体结局数据；几个 study 各给 $`a_{0h}`$ 时要能分出 study | 同左 | 每段 events 和 exposure，或个体结局数据 |
| 协变量使用方式 | 用户选；调整时两边都要个体结局及个体协变量，[regression] | 同左 | 同左；调整时 HR 是 conditional 的 |
| 报告结果与借用诊断量 | Risk difference（在 current 全部病人上平均）；另报 prior ESS $`=\sum_h a_{0h}n_h`$ ，即打折以后算进来的 external 人数 | Mean difference；另报 prior ESS $`=\sum_h a_{0h}n_h`$ | Log HR、RMST difference、每个 arm 在 $`t^*`$ 时的 survival |

### 4.3 Normalized power prior (NPP)

和 fixed power prior 一样把 external 的 likelihood 取 $`a_0`$ 次方，但 $`a_0`$ 不事先定：给它一个 Beta prior，和数据一起估，并按原文除以归一化常数 $`C(a_0)`$ 。在给定模型下两边越不相容，一般而言  $`a_0`$ 越小，所以不看 covariates 时属于A，调整 covariates 时属于C。 $`a_0`$ 的 prior 默认 Beta(1,1)。我们直接调用 hdbayes 算，regression 结构和 fixed power prior 一样。

| | Binary | Continuous | Survival |
|---|---|---|---|
| 实现状态 | 已实现 | 已实现 | 已实现 |
| 借用策略 | 不看 covariates 时：A，基于边际结局相容性的动态借用；调整 covariates 时：C，协变量调整后的结局自适应借用 | 同左 | 同左 |
| 适用的数据情况（第 2 节） | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① | 不看 covariates 时：情况 ①–⑥；调整 covariates 时：情况 ① |
| 用什么算 | hdbayes 0.2.0 `glm.npp`（logistic），要 CmdStan | hdbayes 0.2.0 `lm.npp`（normal linear model），要 CmdStan | hdbayes 0.2.0 `pwe.npp`，要 CmdStan |
| 代码 | [35_engine_power_prior_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_hdbayes.R)；只有汇总结局数据时：[11_engine_npp.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/11_engine_npp.R) | [35_engine_power_prior_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_hdbayes.R)；只有汇总结局数据时：[23_engines_continuous_stage3.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/23_engines_continuous_stage3.R) | [35_engine_power_prior_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_power_prior_survival.R)；只有汇总结局数据时：[28_engine_npp_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/28_engine_npp_survival.R) |
| 结局模型与借用机制 | 每个病人一行： $`y_i\sim\text{Bernoulli}(p_i)`$ ， $`\mathrm{logit}\,p_i=\alpha+\gamma z_i+x_i^\top\beta`$ 。Posterior $`\propto L_{\text{cur}}(\alpha,\gamma,\beta)\,\pi_0(\alpha,\gamma,\beta)\prod_h\Big[\dfrac{L_h(\alpha,\beta)^{a_{0h}}}{C_h(a_{0h})}\,\text{Beta}(a_{0h};a,b)\Big]`$ ， $`C_h(a_0)=\int L_h^{a_0}\pi_0`$ 。每个 study 一个 $`a_{0h}`$ ，各有一个 Beta prior 和自己的 $`C_h`$ （几个 $`a_{0h}`$ 的 posterior 不独立）。几个 study 时是分开归一化的（hdbayes 的做法），所以 $`a_{0h}`$ 实际的 prior 不再正好是写的那个 Beta。External 病人都是 control（ $`z_i=0`$ ），和 current 共用 $`\alpha`$ 、 $`\beta`$ | 每个病人一行： $`y_i\sim N(\alpha+\gamma z_i+x_i^\top\beta,\ \sigma^2)`$ ，current 和 external 所有人共用一个 $`\sigma^2`$ ，一起估。Posterior $`\propto L_{\text{cur}}\,\pi_0\prod_h\big[L_h^{a_{0h}}/C_h(a_{0h})\times\text{Beta}(a_{0h};a,b)\big]`$ ，每个 study 一个 $`a_{0h}`$ 。External 病人都是 control，和 current 共用 $`\alpha`$ 、 $`\beta`$ 、 $`\sigma^2`$ | 时间按上传数据里的切点 $`0=b_0\lt \dots\lt b_K`$ 分段， $`b_K`$ 以后算 censored；第 $`k`$ 段 $`h_i(t)=\lambda_k\exp(\gamma z_i+x_i^\top\beta)`$ （PH）；censoring 和 outcome 独立。所有 external 合成一份，共用一个 $`a_0`$ ：posterior $`\propto L_{\text{cur}}\,\pi_0\,L_{\text{ext}}^{a_0}/C(a_0)\times\text{Beta}(a_0;a,b)`$ 。External 病人都是 control，和 current 共用 $`\lambda_k`$ 、 $`\beta`$ ；只有 current 有 treatment，external 通过共用的 $`\lambda_k`$ 、 $`\beta`$ 间接影响 $`\gamma`$ |
| $`a_0`$ 的 prior | 每个 study 的 $`a_{0h}\sim\text{Beta}(1,1)`$ （默认， $`a`$ 、 $`b`$ 可改），由数据更新 | 每个 study 的 $`a_{0h}\sim\text{Beta}(1,1)`$ （默认，可改），由数据更新 | $`a_0\sim\text{Beta}(1,1)`$ （默认，可改），所有 study 共用一个 |
| $`C(a_0)`$ 怎么算 | 每个 study 在一组 $`a_0`$ 上（默认 0, 0.0025, 0.005, …, 1）用 MCMC 加 bridge sampling 估 $`\log C_h(a_0)`$ ，中间线性插值； $`a_0`$ 的 posterior 落的地方自动加点，最多 4 轮 | 给定 $`a_0`$ 时 $`C_h(a_0)`$ 有精确解（normal-inverse-gamma），不用网格 | 在一组 $`a_0`$ 上（默认 0, 0.0025, 0.005, …, 1）用 MCMC 加 bridge sampling 估 $`\log C(a_0)`$ ，中间线性插值； $`a_0`$ 的 posterior 落的地方自动加点，最多 4 轮 |
| Prior（默认） | $`\pi_0`$ ： $`\alpha\sim N(0,1.8^2)`$ ，在 control rate 上接近 Beta(1,1)； $`\gamma\sim N(0,10^2)`$ ； $`\beta\sim N(0,10^2)`$ | $`\pi_0`$ ： $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD； $`\sigma^2/\sigma_{\text{ref}}^2\sim`$ inverse-gamma(2.1, 1.1)；给定 $`\sigma^2`$ 时 $`\alpha\sim N(0,(100\sigma)^2)`$ ， $`\gamma`$ 、 $`\beta\sim N(0,(10\sigma)^2)`$ | $`\pi_0`$ ：每段 $`\lambda_k\sim`$ half-normal(0, 10)； $`\gamma\sim N(0,10^2)`$ ； $`\beta\sim N(0,10^2)`$ |
| 符号 | $`z_i`$ ：treatment 是 1，control 是 0。 $`x_i`$ ：covariates，在用到的全部记录上减平均、除以 SD，所以 $`\alpha`$ 是 covariates 取平均值时 control 的 log odds， $`\beta`$ 的 prior 按每个 SD 算；不看 covariates 时没有 $`x_i^\top\beta`$ 。 $`L_{\text{cur}}`$ 、 $`L_h`$ ：current、第 $`h`$ 个 external study 的 likelihood； $`\pi_0`$ ：上面那行的初始 prior； $`C_h(a_0)`$ ：第 $`h`$ 个 study 的 power prior 的归一化常数 | $`z_i`$ 、 $`x_i`$ 、 $`L`$ 、 $`\pi_0`$ 、 $`C_h`$ 的意思和 binary 一样； $`\alpha`$ 是 covariates 取平均值时 control 的 mean； $`\gamma`$ 是 mean difference | $`\lambda_k`$ ：control 第 $`k`$ 段的 baseline hazard； $`\gamma`$ ：log HR； $`x_i`$ ：covariates； $`L_{\text{ext}}`$ ：所有 external 病人合起来的 likelihood； $`C(a_0)`$ ：它的 power prior 的归一化常数 |
| 估计与推断 | 每个 posterior draw 上，把 current 每个病人的 $`z`$ 分别设成 1 和 0 算 $`p`$ ，在 current 全部病人上平均，得到 $`p_T`$ 、 $`p_C`$ 和 risk difference； $`a_0`$ 不固定，结果已经对它的 posterior 积分 | Mean difference 就是 $`\gamma`$ ；control、treatment 的 mean 在 current 全部病人上平均；结果已经对 $`a_0`$ 积分 | Log HR 就是 $`\gamma`$ （调整时是 conditional 的）； $`t^*`$ 时的 survival 和 RMST 用同一组 draws 算，调整时在 current 全部病人上平均；都已经对 $`a_0`$ 积分 |
| 只有汇总结局数据时 | 不看 covariates，直接算：给定 $`a_0`$ ， $`p_C`$ 的 posterior 是 Beta，和 fixed power prior 的公式一样；再按 $`a_0`$ 的 posterior 加权平均（数值积分）。几个 study 加起来，共用一个 $`a_0`$ | 不看 covariates，直接算：每个 arm、每个 study 的 SD 当成已知，给定 $`a_0`$ 时 control mean 的 posterior 是 normal；再按 $`a_0`$ 的 posterior 加权平均（数值积分）。几个 study 按 precision 合并，共用一个 $`a_0`$ | 不看 covariates，直接算：给定 $`a_0`$ ，control 每段 hazard 的 posterior 是 Gamma；再按 $`a_0`$ 的 posterior 加权平均（数值积分）。几个 study 共用一个 $`a_0`$ ；treatment 每段的 hazard 自己估，不假设 PH。Log HR 另用一个假设 PH 的 model 算，也按同一个 $`a_0`$ 的 posterior 加权平均 |
| Current 数据要求 | 汇总结局数据或个体结局数据 | 同左 | 个体结局数据 |
| External 数据要求 | 汇总结局数据或个体结局数据；几个 study 时个体结局数据要有 study 列 | 同左 | 每段 events 和 exposure，或个体结局数据 |
| 协变量使用方式 | 用户选；调整时两边都要个体结局及个体协变量，[regression] | 同左 | 用户选；调整时 current 和每个 external study 都要个体结局及个体协变量，HR 是 conditional 的 |
| 报告结果与借用诊断量 | Risk difference（在 current 全部病人上平均）；每个 study 的 $`a_{0h}`$ 的 posterior（mean 和 median；只有汇总结局数据时是共用的那一个 $`a_0`$ ）；prior ESS $`=\sum_h E[a_{0h}]\,n_h`$ | Mean difference；每个 study 的 $`a_{0h}`$ 的 posterior；prior ESS $`=\sum_h E[a_{0h}]\,n_h`$ | Log HR、RMST difference、每个 arm 在 $`t^*`$ 时的 survival； $`a_0`$ 的 posterior |

Continuous 的 variance 两边共用：两边 SD 差很多时 $`a_0`$ 会降到接近 0，原文的 model 就是这样。

### 4.4 Robust MAP

先用几个 external study 做 meta-analysis，预测 current control 的参数（MAP prior），再混进一个很宽的 vague 部分。Current 和 external 冲突时，posterior 里 vague 部分的权重变大，借得少。Vague 部分事先的权重 $`w_R`$ 默认 0.2。按 external study 的个数和看不看 covariates，分四种写法（不看 covariates、两个以上 study 时直接调用作者团队的 RBesT）：

| External study 数 | 不看 covariates | 调整 covariates |
|---|---|---|
| 一个 | 那个 study 的 posterior 直接当 informative 部分，再混 vague 部分（不是 MAP prior，结果里写明） | 不做 MAP（一个 study 估不出 study 之间差多少）。Prior 是两部分的 mixture，都是同一个 regression $`g(E\,y_i)=\beta_0+x_i^\top\beta_x+z_i\gamma`$ ：<br>(1) informative 部分，权重 $`1-w_R`$ ：current 和那个 study 合起来拟合， $`\beta_0`$ 、 $`\beta_x`$ 两边共用，等于 $`a_0=1`$ 的 power prior；<br>(2) vague 部分，权重 $`w_R`$ ：current 有自己的 intercept $`\beta_0^{\text{cur}}`$ （vague prior），斜率 $`\beta_x`$ 仍和那个 study 共用。<br>所以斜率总是从 external 借，只有 control 的水平（intercept）受 robust 保护。Posterior 里两部分的权重按各自的 marginal likelihood 更新。Treatment 系数 $`\gamma`$ 不借。用 hdbayes 的 `glm.post` 和 `glm.logml.post`，照 `glm.rmap` 的混合方法由我们自己拼起来 |
| 两个以上 | RBesT：`gMAP` → `automixfit` → `robustify` → `postmix` | hdbayes `glm.rmap`（CmdStan） |

Survival 上不做整条曲线一个权重的 robust MAP，用的是每段一个开关的 EXNEX（下一节）。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | 不看 covariates 时：A，基于边际结局相容性的动态借用；调整 covariates 时：C，协变量调整后的结局自适应借用 | 同左 |
| 适用的数据情况（第 2 节） | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① |
| 用什么算 | 不看 covariates：RBesT（两个以上 study 用 `gMAP` → `automixfit` → `robustify` → `postmix`；一个 study 不用 MCMC）。调整：hdbayes 0.2.0（两个以上 study 用 `glm.rmap`；一个 study 用 `glm.post` 加 `glm.logml.post`），要 CmdStan | 不看 covariates：RBesT（`gMAP`，family = gaussian → `automixfit` → `robustify` → `postmix`）。调整：hdbayes 0.2.0（两个以上 study 用 `glm.rmap`；一个 study 用 `glm.post` 加 `glm.logml.post`），要 CmdStan |
| 代码 | [14_engine_rmap.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/14_engine_rmap.R)；调整：[38_engine_rmap_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/38_engine_rmap_hdbayes.R) | [22_engines_continuous.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/22_engines_continuous.R)；调整：[38_engine_rmap_hdbayes.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/38_engine_rmap_hdbayes.R) |
| 结局模型与借用机制（不看 covariates，两个以上 study） | $`y_h\sim\text{Bin}(n_h,p_h)`$ ， $`\mathrm{logit}\,p_h\sim N(\mu,\tau^2)`$ 。MAP prior 是一个新 study 的 control rate 的 predictive distribution，用最多 4 个 Beta 的 mixture 近似（按 AIC 选个数）。Prior $`=(1-w_R)\,\text{MAP}+w_R\,\text{Beta}(1,1)`$ ；current control $`y_C\sim\text{Bin}(n_C,p_C)`$ 更新以后，mixture 各部分的权重按各自的 marginal likelihood 重新算 | $`\bar y_h\sim N(\theta_h,\ s_h^2/n_h)`$ （各 study 的 SD 当已知）， $`\theta_h\sim N(\mu,\tau^2)`$ 。MAP prior 用最多 4 个 normal 的 mixture 近似。Prior $`=(1-w_R)\,\text{MAP}+w_R\,N(m_R,\ \sigma_h^2/n_R)`$ ；current control $`\bar y_C\sim N(\theta_C,\ s_C^2/n_C)`$ 更新，权重按 marginal likelihood 重新算 |
| 结局模型与借用机制（不看 covariates，一个 study） | 不做 MAP。Informative 部分直接用 Beta $`(1+y_h,\ 1+n_h-y_h)`$ ；prior $`=(1-w_R)\,\text{Beta}(1+y_h,1+n_h-y_h)+w_R\,\text{Beta}(1,1)`$ | 不做 MAP。Informative 部分直接用 $`N(\bar y_h,\ s_h^2/n_h)`$ ；vague 部分 $`N(m_R,\ s_h^2/n_R)`$ |
| 结局模型与借用机制（调整） | 每个 study 一个 logistic regression： $`\mathrm{logit}\,p_{ij}=\beta_{0j}+x_i^\top\beta_{xj}+z_i\gamma_j`$ 。两个以上 study：intercept 和每个斜率在 study 之间可交换， $`\beta_{kj}\sim N(\mu_k,s_k^2)`$ ；current 系数的 MAP prior 和 vague prior 按 $`(1-w_R):w_R`$ 混合，posterior 里两部分的权重由各自的 marginal likelihood（bridge sampling）算。一个 study：informative 部分把 current 和那个 study 合起来拟合（共用 intercept 和斜率）；vague 部分 current 有自己的 intercept，斜率仍和那个 study 共用；按同样方式混合。External 没有 treatment，所以 $`\gamma`$ 不借 | 每个 study 一个 normal regression： $`y_{ij}\sim N(\beta_{0j}+x_i^\top\beta_{xj}+z_i\gamma_j,\ \sigma_j^2)`$ ，每个 study 自己的 $`\sigma_j^2`$ 。两个以上 study：intercept 和斜率在 study 之间可交换，MAP prior 和 vague prior 按 $`(1-w_R):w_R`$ 混合，权重由 marginal likelihood 算。一个 study：和 binary 一样，informative 部分合起来拟合，vague 部分 current 有自己的 intercept、斜率共用；两边共用一个 $`\sigma^2`$ 。 $`\gamma`$ 不借 |
| 借用参数 | $`w_R`$ ：vague 部分的权重，默认 0.2；0 就是不加 robust 的 MAP prior | $`w_R`$ 默认 0.2；vague 部分的中心 $`m_R`$ 不看 covariates 时默认是 MAP prior 的 mean，调整时默认是 $`m_0`$ ；信息量 $`n_R`$ 默认 1 个病人 |
| Prior（默认） | 不看 covariates： $`\tau\sim`$ HalfNormal(1)（logit 尺度）， $`\mu\sim N(0,2^2)`$ ；vague 部分 Beta(1,1)；treatment rate $`p_T\sim\text{Beta}(1,1)`$ 。调整：intercept 和斜率的共同中心 $`\mu_k`$ ：intercept $`N(0,2^2)`$ ，斜率 $`N(0,10^2)`$ （每个 covariate SD）；intercept 和每个斜率的 $`s_k\sim`$ HalfNormal(1)；只有 current 有 treatment， $`\gamma\sim N(0,10^2)`$ | $`\sigma_h=\sqrt{\sum_h n_h/\sum_h(1/se_h^2)}`$ 是 external 的参考 SD。不看 covariates： $`\tau\sim`$ HalfNormal( $`\sigma_h/2`$ )； $`\mu\sim N(m_0,\sigma_h^2)`$ ， $`m_0`$ 必须填（external 合并均值或一个数）；treatment mean $`\sim N(0,(100\sigma_{\text{ref}})^2)`$ ， $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD。调整：共同中心 $`\mu_k`$ ：intercept $`N(m_0,\sigma_h^2)`$ ，斜率 $`N(0,(100\sigma_h)^2)`$ ；intercept 和每个斜率的 $`s_k\sim`$ HalfNormal( $`\sigma_h/2`$ )；每个 study 的 $`\sigma_j^2\sim`$ half-normal $`(0,((10\sigma_h)^2)^2)`$ ； $`\gamma\sim N(0,(100\sigma_h)^2)`$ |
| 符号 | $`y_h,n_h`$ ：第 $`h`$ 个 external study 的 control events 和人数； $`p_h`$ ：它的 rate； $`\mu`$ ：各 study logit rate 的共同中心； $`\tau`$ ：study 之间差多少； $`w_R`$ ：vague 部分事先定的权重。调整时 $`x_i`$ 是 covariates（在全部记录上减平均、除以 SD）， $`z_i`$ 是 treatment（1/0）， $`s_k`$ 是第 $`k`$ 个系数在 study 之间的 SD | $`\bar y_h,s_h,n_h`$ ：第 $`h`$ 个 study 的 mean、SD、人数， $`se_h=s_h/\sqrt{n_h}`$ ； $`\theta_h`$ ：它的真实 mean； $`\mu`$ 、 $`\tau`$ ：共同中心和 study 之间的 SD； $`m_R`$ 、 $`n_R`$ ：vague 部分的中心和信息量。调整时 $`x_i`$ 、 $`z_i`$ 、 $`s_k`$ 和 binary 一样， $`\sigma_j`$ 是第 $`j`$ 个 study 的 residual SD |
| 估计与推断 | 不看 covariates：control 的 posterior 是 Beta mixture（精确）；treatment 的 posterior 是 Beta $`(1+y_T,\ 1+n_T-y_T)`$ ；risk difference 用 posterior draws 算（默认 20,000 个），判定概率精确算。调整：每个 posterior draw 上，把 current 每个病人的 $`z`$ 分别设成 1 和 0 算 $`p`$ ，在 current 全部病人上平均 | 不看 covariates：control 的 posterior 是 normal mixture，treatment 是 normal（SD 当已知），mean difference 的分布按 normal mixture 的公式精确算。调整：mean difference 就是 $`\gamma`$ |
| Current 数据要求 | 每个 arm 的 n 和 events；调整时个体结局及个体协变量 | 每个 arm 的 n、mean、SD；调整时个体结局及个体协变量 |
| External 数据要求 | 每个 study 的汇总结局数据；调整时个体结局及个体协变量，几个 study 时要有 study 列 | 同左 |
| 协变量使用方式 | 用户选；调整时 [regression] | 同左 |
| 报告结果与借用诊断量 | Risk difference；事先定的 informative 权重 $`1-w_R`$ 和 posterior 里的 informative 权重分开报；不看 covariates 时报 prior ESS（elir、moment、morita 三种分开报），两个以上 study 时还报 $`\tau`$ 的 posterior | Mean difference；informative 权重同左；不看 covariates 时报 prior ESS（以 $`\sigma_h`$ 为 SD 的病人数），两个以上 study 时还报 $`\tau`$ 的 posterior |

**MAP prior 不另列**：两个以上 study 时，把 $`w_R`$ 设成 0 就是不加 robust 的 MAP prior。所有 study 都可交换的普通 BHM 把 current 和 external 一起拟合，理论上结果和 MAP prior 一样（Schmidli et al. 2014；平台把 MAP prior 近似成 mixture，所以只是很接近），也不另列。一个 study 时 $`w_R=0`$ 等于把那个 study 全部借进来，不是 MAP。一个 study 时不做 gMAP， $`\tau`$ 、 $`\mu`$ 的 prior 和 $`m_0`$ 都用不上（调整时 $`m_0`$ 是共用 intercept 的 prior 中心）。只有 2 个 external study 时， $`\tau`$ 主要由它的 prior 定，结果里有警告。

### 4.5 EXNEX（survival）

Survival 上的 robust MAP。时间切成几段，每段 current control 的 log hazard 要么和 external 可交换（EX，用 external 的 MAP），要么不可交换（NEX，用一个 vague prior），每段各有一个开关。所以 current 只在某几段和 external 不同时，只在那几段少借。每段 EX 的 prior 概率 $`\pi_k`$ 默认 0.5。Treatment 用原文的 PH model。

| | Survival |
|---|---|
| 实现状态 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 |
| 适用的数据情况（第 2 节） | 情况 ①–⑥ |
| 用什么算 | JAGS（rjags），核心代码照 Roychoudhury & Neuenschwander (2020) 附录的 model 写；要装 JAGS |
| 代码 | [27_engine_surv_exnex.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/27_engine_surv_exnex.R)；model：[26_survborrowpaper_core.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/26_survborrowpaper_core.R) |
| 结局模型与借用机制 | 时间按上传数据里的切点分 $`K`$ 段（至少 2 段）。第 $`j`$ 个 study 第 $`k`$ 段： $`r_{jk}\sim\text{Poisson}(\lambda_{jk}E_{jk})`$ ， $`\theta_{jk}=\log\lambda_{jk}`$ 。External： $`\theta_{jk}\sim N(\mu_k,\tau_k^2)`$ ；相邻段连起来， $`\mu_1\sim N(\eta,\tau_{\text{time}}^2)`$ ， $`\mu_k\sim N(\mu_{k-1}+\rho_{k-1},\ w\,\tau_{\text{time}}^2)`$ 。Current control 每段各有一个开关：以概率 $`\pi_k`$ 取 EX， $`\theta_{Ck}\sim N(\mu_k,\tau_k^2)`$ ；否则取 NEX， $`\theta_{Ck}\sim N(m_k,s_k^2)`$ 。Treatment：每段 $`\lambda_{Tk}=\lambda_{Ck}e^{\gamma}`$ （PH），所有段共用 $`\gamma`$ |
| 借用参数 | $`\pi_k`$ ：每段 EX 的 prior 概率，默认 0.5（可每段各填；1 就是只用 MAP，0 就是不借）；NEX 中心 $`m_k`$ 默认是每段 MAP prior 的 mean；NEX 的 SD $`s_k`$ 默认 1，约一个 event 的信息 |
| Prior（默认） | $`\eta\sim N(\log(\text{historical total events}/\text{total exposure}),\ 1)`$ ； $`\rho_k\sim N(0,1)`$ ； $`\tau_k\sim`$ HalfNormal(0.5)； $`\tau_{\text{time}}\sim\text{logN}(\log 0.25,\ 0.707^2)`$ ； $`w\sim U(0,1)`$ ； $`\gamma\sim N(0,10^2)`$ 。算 MAP 和做分析用同一套。不借的参照（只用 current control）用 $`\eta\sim N(0,10^2)`$ ，其余一样 |
| 符号 | $`r_{jk},E_{jk}`$ ：第 $`j`$ 个 study 第 $`k`$ 段的 events 和 exposure； $`\lambda`$ ：hazard； $`C`$ 是 current control， $`T`$ 是 treatment； $`\mu_k`$ ：第 $`k`$ 段 external log hazard 的共同中心； $`\tau_k`$ ：第 $`k`$ 段 study 之间差多少； $`\eta`$ ：第一段的中心； $`\rho_k`$ ：相邻段之间的变化； $`\tau_{\text{time}}`$ 、 $`w`$ ：段与段之间连得多紧； $`\gamma`$ ：log HR |
| 估计与推断 | 带 treatment 的那一次 fit 出全部结果：log HR 就是 $`\gamma`$ ；每个 draw 上由 $`\lambda_{Ck}`$ 、 $`\lambda_{Tk}`$ 算 $`t^*`$ 时的 survival 和 RMST。 $`t^*`$ 默认取两个 current arm 里较短的最长随访，不超过最后一个切点。Prior ESS：每段把 $`\pi_k\,\text{MAP}_k+(1-\pi_k)\,\text{NEX}_k`$ 用 ELIR 算成 events，各段加起来（effective number of events）。借了多少 events：只用 current control 的 EXNEX fit 的 posterior ENE，减去不借参照的 posterior ENE |
| 一个 external study | 不做 MAP，EX 部分直接用那个 study： $`\theta_{Ck}\sim N(\log(r_{hk}/E_{hk}),\ 1/r_{hk})`$ ；某段没有 event 时按 0.5 个 event 算，没有 exposure 的段不借； $`\eta`$ 、 $`\rho`$ 、 $`\tau`$ 这些 prior 用不上；不借的参照换成同一个 model、每段 $`\pi_k=0`$ |
| Current 数据要求 | 个体结局数据（程序算成每个 arm 每段的 events 和 exposure） |
| External 数据要求 | 每个 study 每段的 events 和 exposure（或个体结局数据）；至少两段；两个以上 study 合起来一个 event 都没有时， $`\eta`$ 的中心要填一个数；只有一个 study、某段没有 exposure 时，那一段的 $`m_k`$ 要填一个数 |
| 协变量使用方式 | 不用 |
| 报告结果与借用诊断量 | Log HR、RMST difference、每个 arm 在 $`t^*`$ 时的 survival；prior ESS（整个 prior，加了 NEX 以后的 events）、posterior ENE 和借了多少 events；每段 current 可交换的 posterior 概率 |

Binary、continuous 的 EXNEX 不做（第 5 节）。

### 4.6 SAM prior

Mixture prior：一部分是 external 的信息，一部分是 vague prior。External 那部分的权重 $`w`$ 由 current control 的数据定：比较 current control 在"等于 external 中心 $`\theta_h`$ "和"差 $`\delta`$ "两种假设下的 likelihood，越像前者 $`w`$ 越大。 $`w`$ 是连续变化的，不是到 $`\delta`$ 才一刀切：continuous 默认设置下，差到 $`\delta/2`$ 时 $`w`$ 已经是 0.5。 $`\delta`$ 是用户认为"差到这么多就不该借"的临床差，必须填，没有默认。Binary、continuous 直接调用作者的 SAMprior 算 $`w`$ ；survival 我们自己按闭式算，每次和 SAMprior 对。

| | Binary | Continuous | Survival |
|---|---|---|---|
| 实现状态 | 已实现 | 已实现 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 | 同左 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ①–⑨ | 情况 ①–⑨ | 情况 ①–⑥ |
| 用什么算 | SAMprior 3.0.0（`SAM_weight`、`SAM_prior`）+ RBesT（`postmix` 更新；几个 study 时用 `gMAP` 做 MAP） | SAMprior 3.0.0 的 normal 版（`SAM_weight`、`SAM_prior`）+ RBesT（`postmix`；几个 study 时 `gMAP`） | 我们自己写的闭式（Yang et al. 2023 Web Appendix D 的 exponential model）；每次和 `SAMprior::SAM_weight` 对，差超过 $`10^{-8}`$ 就停 |
| 代码 | [15_engine_sam.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/15_engine_sam.R) | [22_engines_continuous.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/22_engines_continuous.R) | [39_engine_sam_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/39_engine_sam_survival.R) |
| 结局模型与借用机制 | $`y_C\sim\text{Bin}(n_C,p_C)`$ ；prior $`\pi(p_C)=w\,\pi_1+(1-w)\,\pi_0`$ ；posterior 是这个 mixture 的共轭更新，两部分的权重按各自的 marginal likelihood 重新算 | $`\bar y_C\sim N(\theta_C,\ s_C^2/n_C)`$ （SD 当已知）；prior $`\pi(\theta_C)=w\,\pi_1+(1-w)\,\pi_0`$ ；posterior 是共轭更新的 normal mixture | 每个 arm 整段 follow-up 一个常数 hazard（各段 events 和 exposure 加起来）： $`r_C\sim\text{Poisson}(\lambda_C E_C)`$ ；prior $`\pi(\lambda_C)=w\,\text{Gamma}(a+r_h,\ b+E_h)+(1-w)\,\text{Gamma}(a,b)`$ ；treatment $`\lambda_T\sim\text{Gamma}(0.001+r_T,\ 0.001+E_T)`$ |
| 权重 $`w`$ | $`R=\max\{L(\theta_h-\delta),L(\theta_h+\delta)\}/L(\theta_h)`$ ， $`L`$ 是 current control 的 binomial likelihood， $`\theta_h\pm\delta`$ 截在 $`[0.01,0.99]`$ ； $`w=1/(1+R/\text{odds})`$ | 同一个式子， $`L`$ 是 current control mean 的 normal likelihood，SD 用 current control 的样本 SD | 同一个式子， $`L(\lambda)=\lambda^{r_C}e^{-\lambda E_C}`$ |
| 借用参数 | $`\delta`$ ：rate 的差，必须填；prior odds 默认 1（就是 likelihood ratio 的权重），小于 1 借得少 | $`\delta`$ ：mean 的差（outcome 单位），必须填；prior odds 默认 1 | $`\delta`$ ：control hazard 的差（每单位时间的 events），必须填；prior odds 默认 1 |
| Informative 部分 $`\pi_1`$ | 一个 study：Beta $`(1+y_h,\ 1+n_h-y_h)`$ 。两个以上 study：默认用 RBesT 做 MAP（ $`\mathrm{logit}\,p_h\sim N(\mu,\tau^2)`$ ， $`\tau\sim`$ HalfNormal(1)， $`\mu\sim N(0,2^2)`$ ，最多 4 个 Beta 的 mixture）；可选直接加起来 Beta $`(1+\sum y_h,\ 1+\sum(n_h-y_h))`$ | 一个 study： $`N(\bar y_h,\ se_h^2)`$ 。两个以上 study：默认用 RBesT 做 MAP（ $`\theta_h\sim N(\mu,\tau^2)`$ ， $`\tau\sim`$ HalfNormal( $`\sigma_h/2`$ )， $`\mu\sim N(0,(100\sigma_h)^2)`$ ，最多 4 个 normal 的 mixture）；可选按 precision 合并 $`N\big(\sum\frac{\bar y_h}{se_h^2}\big/\sum\frac{1}{se_h^2},\ 1\big/\sum\frac{1}{se_h^2}\big)`$ | Gamma $`(a+r_h,\ b+E_h)`$ ，所有 external study 加起来，出警告 |
| Prior（默认） | $`\pi_0=\text{Beta}(1,1)`$ ；treatment $`p_T\sim\text{Beta}(1,1)`$ | $`\pi_0=N(\theta_h,\ \sigma_h^2)`$ ，约一个病人的信息；treatment mean $`\sim N(0,(100\sigma_{\text{ref}})^2)`$ | $`a=b=0.1`$ ，即 $`\pi_0=\text{Gamma}(0.1,0.1)`$ ；treatment $`\lambda_T`$ 的 prior Gamma(0.001, 0.001) |
| 符号 | $`y_C,n_C`$ ：current control 的 events 和人数； $`y_h,n_h`$ ：第 $`h`$ 个 external study 的； $`\theta_h`$ ： $`\pi_1`$ 的 mean； $`\pi_0`$ ：vague 部分；odds：没有冲突的 prior odds | $`\bar y_C,s_C,n_C`$ ：current control 的 mean、SD、人数； $`se_h`$ ：第 $`h`$ 个 study 的 SE； $`\sigma_h=\sqrt{\sum n_h/\sum(1/se_h^2)}`$ ，external 的参考 SD（一个 study 时就是它的 SD）； $`\sigma_{\text{ref}}`$ ：current control 的样本 SD； $`\theta_h`$ ： $`\pi_1`$ 的 mean | $`r,E`$ ：total events 和 total exposure，下标 $`C`$ 、 $`T`$ 、 $`h`$ 分别是 current control、treatment、external； $`\lambda_h`$ ：informative 部分的 mean，代替 $`\theta_h`$ |
| 估计与推断 | Control 的 posterior 是 Beta mixture；treatment 的 posterior 是 Beta $`(1+y_T,\ 1+n_T-y_T)`$ ；risk difference 用 posterior draws 算（默认 20,000 个） | Control 的 posterior 是 normal mixture，treatment 是 normal；mean difference 按 normal mixture 的公式算 | 每个 draw 上： $`S(t^*)=e^{-\lambda t^*}`$ ，RMST $`=(1-e^{-\lambda t^*})/\lambda`$ ，log HR $`=\log(\lambda_T/\lambda_C)`$ 。 $`t^*`$ 默认取两个 current arm 里较短的最长随访，不超过最后一个切点 |
| Current 数据要求 | 每个 arm 的 n 和 events | 每个 arm 的 n、mean、SD | 个体结局数据 |
| External 数据要求 | 每个 study 的汇总结局数据 | 同左 | 每段 events 和 exposure（加起来用） |
| 协变量使用方式 | 不用（用 covariates 的是 PS-SAM） | 同左 | 不用 |
| 报告结果与借用诊断量 | Risk difference； $`w`$ ；prior ESS（elir、moment、morita 三种分开报） | Mean difference； $`w`$ ；prior ESS（三种） | RMST difference、每个 arm 在 $`t^*`$ 时的 survival、log HR； $`w`$ ；判定方向用户选（event 是死亡时 hazard 低算好） |

### 4.7 Discount prior

先比 current 和 external control 像不像，得到一个 two-sided 的 posterior tail probability $`\hat p`$ ；再用一条曲线把 $`\hat p`$ 换成权重 $`\alpha`$ ；最后当 $`a_0=\alpha`$ 的 fixed power prior 用。两边哪个方向差了都打折。曲线默认 Weibull cdf（shape 3，scale 0.135）， $`\alpha_{\max}`$ 默认 1。三个 endpoint 都是一次分析一个 $`\alpha`$ ，即作者 package bayesDP 的 `method = "fixed"`。Treatment 不借。

| | Binary | Continuous | Survival |
|---|---|---|---|
| 实现状态 | 已实现 | 已实现 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 | 同左 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ①–⑨ | 情况 ①–⑨ | 情况 ①–⑥ |
| 用什么算 | 我们自己写的程序（Haddad et al. 2017）； $`q`$ 用数值积分精确算；给定 $`\alpha`$ 后和 bayesDP 1.3.9 的 `bdpbinomial(method = "fixed")` 一样 | 我们自己写的程序，各组 SD 当已知， $`q`$ 有闭式。bayesDP 的 `bdpnormal` 要估 variance，所以和它不一样 | 直接调用 bayesDP 1.3.9 里 `bdpsurvival(method = "fixed")` 用的函数，要装 bayesDP 1.3.9；log HR 另用平台的 PH working model |
| 代码 | [20_engine_discount_prior.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/20_engine_discount_prior.R) | [23_engines_continuous_stage3.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/23_engines_continuous_stage3.R) | [40_engine_discount_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/40_engine_discount_survival.R) |
| 结局模型与借用机制 | 第一步：current control 和所有 external control 加起来，各自从 Beta(1,1) 更新： $`\theta_C\sim\text{Beta}(1+y_C,1+n_C-y_C)`$ ， $`\theta_H\sim\text{Beta}(1+y_H,1+n_H-y_H)`$ ； $`q=P(\theta_C\lt \theta_H)`$ ， $`\hat p=2\min(q,1-q)`$ 。第二步： $`\alpha=\alpha_{\max}W(\hat p)`$ 。第三步：control 的 posterior 是 $`\text{Beta}(1+y_C+\alpha y_H,\ 1+n_C-y_C+\alpha(n_H-y_H))`$ ，也就是 $`a_0=\alpha`$ 的 fixed power prior。Treatment 的 rate 从 Beta(1,1) 只用 current treatment 更新 | 第一步：current control 的 mean $`\theta_C`$ 和 external 合并后的 mean $`\theta_H`$ 各自从 control 的 vague prior 更新，都是 normal； $`q=P(\theta_C\lt \theta_H)`$ 有闭式， $`\hat p=2\min(q,1-q)`$ 。第二步： $`\alpha=\alpha_{\max}W(\hat p)`$ 。第三步：control 的 prior 是 vague prior 乘以 external 合并后 likelihood 的 $`\alpha`$ 次方，再用 current control 更新。Treatment 的 mean 只用 current treatment 更新 | 时间按上传数据里的切点分段。第一步：每段 $`k`$ ，current control 和所有 external control 加起来的 hazard 各自从 Gamma(0.001, 0.001) 更新；各段 log hazard 的差按 $`w_k\propto 1/[\psi'(0.001+r_k)+\psi'(0.001+r_{Hk})]`$ 加权成一个数， $`q=P(\text{加权和}\gt 0)`$ 用 Monte Carlo 算， $`\hat p=2\min(q,1-q)`$ 。第二步： $`\alpha=\alpha_{\max}W(\hat p)`$ 。第三步：control 每段的 prior $`\lambda_k\sim\text{Gamma}(0.001+\alpha r_{Hk},\ 0.001+\alpha E_{Hk})`$ ，用 current control 更新后是 $`\text{Gamma}(0.001+r_k+\alpha r_{Hk},\ 0.001+E_k+\alpha E_{Hk})`$ ；treatment 每段 hazard 从 Gamma(0.001, 0.001) 只用 current treatment 更新 |
| 借用机制与参数 | $`\alpha`$ 默认由数据算出来；`fix_alpha` 设成 true 时 $`\alpha=\alpha_{\max}`$ 。曲线 $`W`$ 默认 Weibull 的 cdf（shape 3，scale 0.135），可改成 scaled Weibull 或 identity； $`\alpha_{\max}`$ 默认 1 | $`\alpha`$ 默认由数据算出来；`fix_alpha` 设成 true 时 $`\alpha=\alpha_{\max}`$ 。曲线 $`W`$ 默认 Weibull 的 cdf（shape 3，scale 0.135），可改成 scaled Weibull 或 identity； $`\alpha_{\max}`$ 默认 1 | $`\alpha`$ 默认由数据算出来；`fix_alpha` 设成 true 时 $`\alpha=\alpha_{\max}`$ 。曲线 $`W`$ 默认 Weibull 的 cdf（shape 3，scale 0.135），可改成 scaled Weibull 或 identity； $`\alpha_{\max}`$ 默认 1； $`q`$ 用 100,000 个 draws |
| Prior（默认） | Current control、external control 的起点都是 Beta(1,1)；treatment Beta(1,1) | $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD：control 的 vague prior $`N(0,(100\sigma_{\text{ref}})^2)`$ ；treatment $`N(0,(100\sigma_{\text{ref}})^2)`$ | 每段 hazard 的起点 Gamma(0.001, 0.001)，control、treatment 都一样；log HR working model 里 log HR 的 prior $`N(0,10^2)`$ |
| 符号 | $`y_C,n_C`$ ：current control 的 events 和人数； $`y_H,n_H`$ ：所有 external study 加起来的 events 和人数； $`\hat p`$ 越小两边越不像， $`\alpha`$ 越小 | $`\theta_C`$ ：current control 的 mean； $`\theta_H`$ ：各 external study 按 precision 合并的 mean； $`\hat p`$ 越小两边越不像， $`\alpha`$ 越小 | $`r_k,E_k`$ ：current control 第 $`k`$ 段的 events 和 exposure； $`r_{Hk},E_{Hk}`$ ：所有 external study 加起来的； $`\psi'`$ 是 trigamma 函数 |
| 估计与推断 | Risk difference = treatment rate − control rate，两个独立 posterior 之差 | Mean difference = treatment mean − control mean，两个 normal posterior 之差 | RMST difference 和每个 arm 在 $`t^*`$ 时的 survival，从两个 arm 的 hazard draws 算。Log HR 另用 PH working model：每段 treatment hazard = control hazard × $`e^{\beta}`$ ，control 用上面这个（更新前的）prior；bayesDP 自己的加权 log HR 放在诊断里 |
| Current 数据要求 | 每个 arm 的 n 和 events | 每个 arm 的 n、mean、SD | 个体结局数据 |
| External 数据要求 | 每个 study 的 n 和 events；几个 study 加起来，共用一个 $`\alpha`$ | 每个 study 的 n、mean、SD；几个 study 按 precision 合并，共用一个 $`\alpha`$ | 每段 events 和 exposure；几个 study 加起来，共用一个 $`\alpha`$ |
| 协变量使用方式 | 不用 | 不用 | 不用 |
| 报告结果与借用诊断量 | Risk difference；另报 $`\alpha`$ 、 $`\hat p`$ 和 prior ESS $`=2+\alpha n_H`$ | Mean difference；另报 $`\alpha`$ 、 $`\hat p`$ 和 prior ESS $`=\sigma_{\text{ref}}^2\times`$ control prior 的 precision | RMST difference、每个 arm 在 $`t^*`$ 时的 survival、log HR；另报 $`\alpha`$ 、 $`\hat p`$ 和 prior ESS（各段 control Gamma prior 的 shape 之和，单位是 events） |

### 4.8 Test-then-pool

先检验 current control 和 external control 的 outcome 有没有差异：没有拒绝"相等"就把两组合并当 control，拒绝了就只用 current control。第二步做 frequentist 的 treatment 比较。没有拒绝不等于证明了相等，这是这个方法的已知弱点。没有 prior。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ①–⑨ | 情况 ①–⑨ |
| 用什么算 | 我们自己写，照 Viele et al. (2014) | 我们自己写，照 Li, Liu & Snavely (2020) 第 2.1 节 |
| 代码 | [18_engine_test_then_pool.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/18_engine_test_then_pool.R) | [23_engines_continuous_stage3.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/23_engines_continuous_stage3.R) |
| 结局模型与借用机制 | 第一步： $`H_0: p_C=p_H`$ ，two-sided Fisher exact test； $`p\gt \alpha_{\text{test}}`$ 就合并，把 external 的人当 current control，control rate 用 $`(y_C+y_H)/(n_C+n_H)`$ ；否则只用 current control， $`y_C/n_C`$ 。第二步： $`H_0: p_T=p_C`$ 对 treatment 更好的一边，one-sided Fisher exact test，在 0.025 水平判定 | 第一步： $`\lvert\bar x_C-\bar x_H\rvert\lt z_{1-\alpha_{\text{test}}/2}\sqrt{\sigma_H^2/n_H+\sigma_C^2/n_C}`$ 就合并，control mean 用 $`(n_C\bar x_C+n_H\bar x_H)/(n_C+n_H)`$ ；否则只用 $`\bar x_C`$ 。第二步：treatment 减 control 的 one-sided z-test，SD 当已知 |
| 借用机制与参数 | 第一步检验的水平 $`\alpha_{\text{test}}`$ ，默认 0.05；0 是总合并，1 是从不合并。只有全借和不借两种 | 第一步检验的水平 $`\alpha_{\text{test}}`$ ，默认 0.05；0 是总合并，1 是从不合并。只有全借和不借两种 |
| Prior | 没有，是 frequentist 方法 | 没有，是 frequentist 方法 |
| 符号 | $`p_C,p_H,p_T`$ ：current control、external control、treatment 的 rate； $`y,n`$ ：events 和人数 | $`\bar x,\sigma,n`$ ：各组的 mean、SD、人数， $`H`$ 是 external， $`C`$ 是 current control |
| 估计与推断 | Risk difference = treatment rate − control rate（合并时 control rate 用合并后的）；one-sided Fisher p 值。只做 treatment 对 control、差对 0 的比较；分析计划设了别的量或不为 0 的 threshold 时，照样给估计，但不下 decision | Mean difference = treatment mean − control mean（合并时 control mean 用合并后的）；one-sided z-test 的 p 值 |
| Current 数据要求 | 每个 arm 的 n 和 events | 每个 arm 的 n、mean、SD |
| External 数据要求 | 每个 study 的 n 和 events；几个 study 直接加起来（等于假设各 study 可以互换） | 每个 study 的 n、mean、SD；几个 study 按人数合成一个 mean |
| 协变量使用方式 | 不用 | 不用 |
| 报告结果与借用诊断量 | Risk difference、one-sided p、合并了没有和合并进来的 external 人数 | Mean difference、one-sided p、合并了没有和合并进来的 external 人数 |

Survival 原文没有，我们也没有。

### 4.9 Commensurate prior

Current control 的参数以 external 的为中心，允许差多少由一个 precision $`\tau`$ 定， $`\tau`$ 和数据一起估：两边越像， $`\tau`$ 越大，借得越多。我们直接调用 psborrow2 算，它只让 control 的 intercept（survival 是每段 baseline）经过 $`\tau`$ ；covariates 的斜率两边共用，treatment 不借。 $`\tau`$ 的 prior 是最影响结果的参数，默认 Gamma(0.001, 0.001)。

| | Binary | Continuous | Survival |
|---|---|---|---|
| 实现状态 | 已实现 | 已实现 | 已实现 |
| 借用策略 | 不看 covariates 时：A，基于边际结局相容性的动态借用；调整 covariates 时：C，协变量调整后的结局自适应借用 | 同左 | A，基于边际结局相容性的动态借用 |
| 适用的数据情况（第 2 节） | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① | 不看 covariates 时：情况 ①–⑨；调整 covariates 时：情况 ① | 情况 ①–⑥ |
| 用什么算 | psborrow2 0.0.5.1 的 hierarchical commensurate prior（logistic），要 CmdStan | psborrow2 0.0.5.1 的 hierarchical commensurate prior（normal），要 CmdStan | psborrow2 0.0.5.1 的 piecewise exponential commensurate model，要 CmdStan |
| 代码 | [19_engine_commensurate.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/19_engine_commensurate.R)；只有汇总结局数据时：[19_engine_commensurate.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/19_engine_commensurate.R) | [19_engine_commensurate.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/19_engine_commensurate.R)；只有汇总结局数据时：[23_engines_continuous_stage3.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/23_engines_continuous_stage3.R) | [31_engine_commensurate_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/31_engine_commensurate_survival.R)；只有汇总结局数据时：[31_engine_commensurate_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/31_engine_commensurate_survival.R) |
| 结局模型与借用机制 | 每个病人一行： $`y_i\sim\text{Bernoulli}(p_i)`$ ， $`\mathrm{logit}\,p_i=\alpha_{e(i)}+\gamma z_i+x_i^\top\beta`$ ； $`\alpha_{\text{cur}}\sim N(\alpha_{\text{ext}},1/\tau)`$ 。Covariates 的斜率 $`\beta`$ 两边共用；只有 current 有 treatment， $`\gamma`$ 不借；几个 external study 合成一个 external | 每个病人一行： $`y_i\sim N(\alpha_{e(i)}+\gamma z_i+x_i^\top\beta,\ \sigma^2)`$ ，所有人共用一个 $`\sigma`$ ，一起估； $`\alpha_{\text{cur}}\sim N(\alpha_{\text{ext}},1/\tau)`$ 。 $`\beta`$ 两边共用， $`\gamma`$ 不借；几个 external study 合成一个 external。实际在 $`y/\sigma_{\text{ref}}`$ 上拟合，结果换回原单位 | 时间按上传数据里的切点分段，最后一个切点以后算 censored。External（几个 study 合成一个）每段 log hazard $`\theta_{Hk}`$ ；current control 每段 $`\theta_{Ck}\sim N(\theta_{Hk},1/\tau)`$ ，所有段共用一个 $`\tau`$ ，相邻段不平滑。Treatment：每段 hazard = current control hazard × $`e^{\gamma}`$ （PH）， $`\gamma`$ 不借 |
| 借用机制与参数 | $`\tau`$ 和数据一起估；prior 默认 $`\tau\sim\text{Gamma}(0.001,0.001)`$ 。这个 prior 不是"没有信息"：约 99.4% 的质量在 $`\tau\lt 1`$ （借得少的一侧），右边尾巴又很长 | $`\tau`$ 和数据一起估；prior 默认 $`\tau\sim\text{Gamma}(0.001,\ 0.001\,\sigma_{\text{ref}}^2)`$ ，等于 $`\tau\sigma_{\text{ref}}^2\sim\text{Gamma}(0.001,0.001)`$ ，借多少不随 outcome 的单位变 | $`\tau`$ 和数据一起估；prior 默认 $`\tau\sim\text{Gamma}(0.001,0.001)`$ |
| Prior（默认） | $`\alpha_{\text{ext}}\sim N(0,10^2)`$ ； $`\gamma\sim N(0,10^2)`$ ；每个 covariate 的斜率 $`N(0,10^2)`$ （按 covariate 的每个 SD 算） | $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD： $`\alpha_{\text{ext}}\sim N(0,(100\sigma_{\text{ref}})^2)`$ ； $`\gamma\sim N(0,(100\sigma_{\text{ref}})^2)`$ ；每个 covariate 的斜率 $`N(0,(100\sigma_{\text{ref}})^2)`$ （按 covariate 的每个 SD 算）； $`\sigma`$ 的 prior 是限在正数的 Cauchy（中心 $`\sigma_{\text{ref}}`$ ，scale $`5\sigma_{\text{ref}}`$ ） | 每段 $`\theta_{Hk}\sim N(0,10^2)`$ ； $`\gamma\sim N(0,10^2)`$ |
| 符号 | $`e(i)`$ ：病人 $`i`$ 来自 current 还是 external； $`z_i`$ ：treatment 是 1，control 是 0； $`x_i`$ ：covariates； $`\tau`$ 越大两边越像、借得越多 | $`e(i)`$ 、 $`z_i`$ 、 $`x_i`$ 、 $`\tau`$ 的意思和 binary 一样； $`\sigma`$ ：所有病人共用的 SD | $`\theta_{Ck},\theta_{Hk}`$ ：current control、external 第 $`k`$ 段的 log hazard； $`\gamma`$ ：log HR |
| 估计与推断 | 每个 posterior draw 上，把 current 每个病人的 $`z`$ 分别设成 1 和 0 算 $`p`$ ，在 current 全部病人上平均，得到 $`p_T`$ 、 $`p_C`$ 和 risk difference。不看 covariates 时就是 $`\mathrm{logit}^{-1}(\alpha_{\text{cur}}+\gamma)-\mathrm{logit}^{-1}(\alpha_{\text{cur}})`$ | Mean difference 就是 $`\gamma`$ | Log HR 就是 $`\gamma`$ ；RMST 和 $`t^*`$ 时的 survival 用同一次 fit 的 draws 算 |
| 只有汇总结局数据时 | 不看 covariates：model 一样，likelihood 直接写成 $`y\sim\text{Bin}(n,p)`$ ，用我们自己写的 Stan 程序抽样，不用 psborrow2 | 不看 covariates：每个 arm 的 SD 当成已知，给定 $`\tau`$ 时都是 normal，对 $`\tau`$ 做数值积分，不用 psborrow2 | Model 一样，likelihood 直接用每段的 events 和 exposure，用我们自己写的 Stan 程序抽样，不用 psborrow2 |
| Current 数据要求 | 汇总结局数据或个体结局数据 | 同左 | 个体结局数据（程序算成每个 arm 每段的 events 和 exposure） |
| External 数据要求 | 汇总结局数据或个体结局数据 | 同左 | 每段 events 和 exposure，或个体结局数据；至少两段；最后一段所有组都没人时停下 |
| 协变量使用方式 | 用户选；用的话两边都要有个体结局及个体协变量，[regression]；只有汇总结局数据时不看 covariates | 同左 | 不用 |
| 报告结果与借用诊断量 | Risk difference（在 current 全部病人上平均）；另报 $`\tau`$ 的 posterior median 和 $`\alpha_{\text{cur}}-\alpha_{\text{ext}}`$ ；不报 prior ESS（原文和 package 都没有） | Mean difference（ $`\gamma`$ ）；另报 $`\tau`$ 的 posterior median 和 $`\alpha_{\text{cur}}-\alpha_{\text{ext}}`$ ；不报 prior ESS | Log HR、RMST difference、每个 arm 在 $`t^*`$ 时的 survival；另报 $`\tau`$ 的 posterior median；不报 prior ESS |

### 4.10 EB power prior

Power prior 的权重用 empirical Bayes 估：取让 current control 的 marginal likelihood 最大的 $`\hat\delta`$ ，再把它当固定的 $`a_0`$ 。和 fixed power prior 的 hdbayes regression 不是同一个 model：用 Gravestock & Held 的 normal 写法，我们自己写。

| | Continuous |
|---|---|
| 实现状态 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 |
| 适用的数据情况（第 2 节） | 情况 ①–⑨ |
| 用什么算 | 我们自己写的闭式，照 Gravestock & Held (2017) 补充材料 A.3 的式 (4) 和 A.1 的 posterior |
| 代码 | [32_engine_eb_pp_normal.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/32_engine_eb_pp_normal.R) |
| 结局模型与借用机制 | Control mean $`\theta`$ ：external 的 likelihood $`N(\bar x_H;\theta,se_H^2)`$ 取 $`\delta`$ 次方，乘 flat prior，再乘 current control 的 likelihood $`N(\bar x_C;\theta,se_C^2)`$ 。 $`\hat\delta`$ 取让 $`\bar x_C`$ 的 marginal likelihood 最大的值，有闭式： $`d=\bar x_C-\bar x_H`$ ， $`d^2\le se_H^2+se_C^2`$ 时 $`\hat\delta=1`$ ，否则 $`\hat\delta=se_H^2/(d^2-se_C^2)`$ 。Control mean 的 posterior 是 normal，precision $`=\hat\delta/se_H^2+1/se_C^2`$ ，mean $`=(\hat\delta\,\bar x_H/se_H^2+\bar x_C/se_C^2)/\text{precision}`$ ；把 $`\hat\delta`$ 当已知，不算它的不确定性。Treatment 不借 |
| 借用机制与参数 | $`\hat\delta`$ 由数据算出来，不能直接填；没有要调的参数 |
| Prior（默认） | Control mean 的起点是 flat prior（方法本身的定义，分析计划里的 control vague prior 不用）；treatment mean $`N(0,(100\sigma_{\text{ref}})^2)`$ ， $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD |
| 符号 | $`\bar x_C,se_C`$ ：current control 的 mean 和 SE； $`\bar x_H,se_H`$ ：external 的 mean 和 SE，几个 study 先按 precision 合成一个，只估一个 $`\delta`$ （Gravestock & Held 2019 的 Pooled）；SE = SD / $`\sqrt n`$ ，SD 当已知 |
| 估计与推断 | Mean difference = treatment mean − control mean，两个 normal posterior 之差 |
| Current 数据要求 | 每个 arm 的 n、mean、SD；SE 要大于 0 |
| External 数据要求 | 每个 study 的 n、mean、SD；SE 要大于 0 |
| 协变量使用方式 | 不用 |
| 报告结果与借用诊断量 | Mean difference；另报 $`\hat\delta`$ 和 prior ESS $`=\hat\delta\,\sigma_{\text{ref}}^2/se_H^2`$ （按 current control 的 SD 算的病人数） |

Binary、survival 不做（第 5 节）。

### 4.11 EB-rMAP

Robust MAP 的 vague 部分权重不事先定，按 current control 的数据选：在 $`0,0.01,\dots,1`$ 里，选让 current control 的 prior predictive p 值达到门槛 $`\gamma`$ 的最小 vague 权重；没有一个达到就取 1，只用 vague 部分。门槛 $`\gamma`$ 默认 binary 0.80、continuous 0.85，越高借得越少。我们直接调作者的 EBrmap package。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ①–⑨ | 情况 ①–⑨ |
| 用什么算 | 权重用作者的 EBrmap 1.0（`EB_rMAP()`）算；MAP 部分用 RBesT 的 `gMAP` 和 `automixfit`；更新用 RBesT 的 `postmix` | 权重用作者的 EBrmap 1.0（`EB_rMAP()`）算；MAP 部分用 RBesT 的 `gMAP` 和 `automixfit`；更新用 RBesT 的 `postmix` |
| 代码 | [39_engine_eb_rmap.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/39_engine_eb_rmap.R) | [39_engine_eb_rmap.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/39_engine_eb_rmap.R) |
| 结局模型与借用机制 | Control rate 的 prior $`f_w=(1-w)\,\text{MAP}+w\,\text{Beta}(1,1)`$ 。MAP：两个以上 study 时 $`\mathrm{logit}\,p_h\sim N(\mu,\tau^2)`$ ，近似成最多 4 个 Beta 的 mixture；一个 study 时直接用 $`\text{Beta}(1+y_h,1+n_h-y_h)`$ 。 $`w_{EB}`$ 是 $`0,0.01,\dots,1`$ 里最小的、让 $`\text{ppp}=2\min\{P_w(Y_C\ge y_C+1),\ P_w(Y_C\le y_C)\}\ge\gamma`$ 的 $`w`$ （照作者代码，上尾不含观测值那一格）；没有就取 1。再用 current control 更新 $`f_{w_{EB}}`$ 。Treatment 不借 | Control mean 的 prior $`f_w=(1-w)\,\text{MAP}+w\,N(m_R,\sigma^2)`$ 。MAP：两个以上 study 时 $`\theta_h\sim N(\mu,\tau^2)`$ ，近似成最多 4 个 normal 的 mixture；一个 study 时直接用 $`N(\bar x_h,s_h^2/n_h)`$ 。ppp 是 current control mean 的 prior predictive p 值， $`\bar Y_C\mid\theta\sim N(\theta,\sigma^2/n_C)`$ ； $`w_{EB}`$ 的选法和 binary 一样。再用 current control 更新。Treatment 不借 |
| 借用机制与参数 | 门槛 $`\gamma`$ ，默认 0.80（论文的值），可改； $`\gamma`$ 越高借得越少 | 门槛 $`\gamma`$ ，默认 0.85（论文的值），可改； $`\gamma`$ 越高借得越少 |
| Prior（默认） | MAP 部分： $`\tau\sim`$ HalfNormal(1)， $`\mu\sim N(0,2^2)`$ （logit 尺度）；vague 部分 Beta(1,1)；treatment Beta(1,1) | MAP 部分： $`\tau\sim`$ HalfNormal( $`\sigma_h/2`$ )， $`\mu\sim N(m_0,\sigma_h^2)`$ ， $`m_0`$ 必须填（external 合并均值或一个数）；vague 部分 $`N(m_R,\sigma^2)`$ ， $`m_R`$ 默认是 MAP prior 的均值，信息量约一个病人；treatment $`N(0,(100\sigma_{\text{ref}})^2)`$ |
| 符号 | $`y_C,n_C`$ ：current control 的 events 和人数； $`y_h,n_h`$ ：第 $`h`$ 个 external study 的； $`w`$ ：vague 部分的权重 | $`\sigma`$ ：病人的 SD，当已知，默认 current control 的样本 SD（ $`\sigma_{\text{ref}}`$ ），也可填一个数。 $`\sigma_h`$ ：external 的 SD； $`\bar x_h,s_h,n_h`$ ：第 $`h`$ 个 study 的 mean、SD、人数 |
| 估计与推断 | Risk difference = treatment rate − control rate，两个 posterior 之差 | Mean difference = treatment mean − control mean |
| Current 数据要求 | 每个 arm 的 n 和 events | 每个 arm 的 n、mean、SD |
| External 数据要求 | 每个 study 的 n 和 events；一个或几个 study（估 $`\tau`$ 最好有 3 个以上） | 每个 study 的 n、mean、SD；一个或几个 study（估 $`\tau`$ 最好有 3 个以上） |
| 协变量使用方式 | 不用 | 不用 |
| 报告结果与借用诊断量 | Risk difference；另报 $`w_{EB}`$ 和 prior ESS（elir、moment、morita 三个都报） | Mean difference；另报 $`w_{EB}`$ 和 prior ESS（elir、moment、morita 三个都报，按 SD $`\sigma`$ 的病人数） |

### 4.12 Elastic prior

先算一个 current control 和 external 差多少的统计量 $`T`$ ，再由 $`g(T)`$ 决定借不借。我们只做原文推荐的 step 版： $`T`$ 不超过门槛就全借（ $`g=1`$ ），超过就不借（ $`g=0`$ ），等于 $`a_0=g`$ 的 fixed power prior。门槛 $`t_{q_0}`$ 是两边一致时 $`T`$ 的第 $`q_0`$ 分位数， $`q_0`$ 用户必须填。

| | Binary | Continuous | Survival |
|---|---|---|---|
| 实现状态 | 已实现 | 已实现 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 | 同左 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ①–⑨ | 情况 ①–⑨ | 情况 ①、②、④、⑤ |
| 用什么算 | 我们自己写，Jiang, Nie & Yuan (2023) 的 step 版；posterior 闭式，不用 MCMC | 我们自己写，Jiang, Nie & Yuan (2023) 的 step 版；posterior 闭式，不用 MCMC | 我们自己写，Jiang, Nie & Yuan (2023) 附录 E 的 step 版；hazard ratio 用一维数值积分，再按条件分布抽各段 hazard，不用 MCMC |
| 代码 | [41_engine_elastic_prior.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/41_engine_elastic_prior.R) | [41_engine_elastic_prior.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/41_engine_elastic_prior.R) | [42_engine_elastic_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/42_engine_elastic_survival.R) |
| 结局模型与借用机制 | $`x_C\sim\text{Bin}(n_C,p_C)`$ ， $`x_T\sim\text{Bin}(n_T,p_T)`$ 。Control 的 prior 是 $`a_0=g`$ 的 fixed power prior： $`p_C\sim\text{Beta}(1+g\,x_H,\ 1+g(n_H-x_H))`$ ，再用 current control 更新。 $`T=\max(n_C,n_H)^{-1/4}\times`$ current control 对 external 的 2×2 表的 Pearson chi-square（不加连续性校正）； $`T\le t_{q_0}`$ 时 $`g=1`$ ，否则 $`g=0`$ 。Treatment 不借 | $`\bar y_C\sim N(\mu_C,\ s_C^2/n_C)`$ ， $`\bar y_T\sim N(\mu_T,\ s_T^2/n_T)`$ ，各组 SD 用样本 SD、当已知。Control 的 prior 是 $`a_0=g`$ 的 fixed power prior：precision $`=1/s_0^2+g\,n_H/s_H^2`$ ，mean 是 $`m_0`$ 和 $`\bar y_H`$ 按 precision 加权；vague prior 很宽时就是原文的 $`N(\bar y_H,\ s_H^2/(g\,n_H))`$ 。 $`T=\max(n_C,n_H)^{-1/4}\times\lvert t\rvert`$ ， $`t`$ 是 current control 对 external 的两样本 t 统计量（pooled SD）； $`T\le t_{q_0}`$ 时 $`g=1`$ ，否则 $`g=0`$ 。Treatment 不借 | PH： $`h(t)=\theta_j\,e^{\beta z}`$ ， $`t`$ 在第 $`j`$ 段（上传数据里的切点）。Control 每段 hazard 的 prior： $`g=1`$ 时 $`\theta_j\sim\text{Gamma}(0.1+D_{Hj},\ 0.1+E_{Hj})`$ ， $`g=0`$ 时 $`\theta_j\sim\text{Gamma}(0.1,\ 0.1)`$ ；所有段共用一个 $`g`$ 。Likelihood 用 current 两个 arm 每段的 events 和 exposure（考虑 censoring）。 $`T=\max(n_C,n_H)^{-1/4}\times\lvert Z\rvert`$ ， $`Z`$ 是 current control 对 external 的 log-rank statistic； $`T\le t_{q_0}`$ 时 $`g=1`$ ，否则 $`g=0`$ 。Log HR 不借 |
| $`q_0`$ | 必须填，没有默认（原文例子用 0.91）。门槛 $`t_{q_0}`$ ：external 固定，current control 的 $`x_C\sim\text{Bin}(n_C,\ x_H/n_H)`$ ，把 $`x_C`$ 的所有取值列出来精确算 | 必须填，没有默认（原文例子用 0.987）。门槛 $`t_{q_0}`$ ：external 固定， $`\bar y_C\sim N(\bar y_H,\ s_H^2/n_C)`$ ， $`s_C^2`$ 按 chi-square 分布，数值积分精确算；这个分布只和 $`n_H`$ 、 $`n_C`$ 有关 | 必须填，没有默认。门槛 $`t_{q_0}`$ ：external 的记录固定，按 external 每段的 events 除以 exposure 模拟 current control，censoring 按 current control 自己的 Kaplan–Meier censoring 分布，模拟 20,000 次 |
| Prior（默认） | Control 的 vague prior Beta(1,1)；treatment Beta(1,1) | $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD：control 的 vague prior $`N(0,(100\sigma_{\text{ref}})^2)`$ ，即 $`m_0=0`$ 、 $`s_0=100\sigma_{\text{ref}}`$ ；treatment $`N(0,(100\sigma_{\text{ref}})^2)`$ | 每段 hazard 的 vague prior Gamma(0.1, 0.1)（附录的例子）；HR $`=e^{\beta}\sim\text{Gamma}(0.01,\ 0.01)`$ （附录没写，我们定的） |
| 符号 | $`x`$ 、 $`n`$ ：events、人数；下标 $`C`$ 、 $`T`$ 、 $`H`$ 是 current control、current treatment、external； $`g`$ ：1 是全借，0 是不借 | $`\bar y`$ 、 $`s`$ 、 $`n`$ ：mean、样本 SD、人数；下标 $`C`$ 、 $`T`$ 、 $`H`$ 是 current control、current treatment、external； $`m_0`$ 、 $`s_0`$ ：control vague prior 的 mean 和 SD； $`g`$ ：1 是全借，0 是不借 | $`\theta_j`$ ：control 第 $`j`$ 段的 hazard； $`z`$ ：treatment 是 1，control 是 0； $`e^{\beta}`$ ：HR； $`D_{Hj}`$ 、 $`E_{Hj}`$ ：external 第 $`j`$ 段的 events 和 exposure |
| 估计与推断 | Control、treatment 的 Beta posterior 各自算，risk difference $`=p_T-p_C`$ | Control、treatment 的 normal posterior 闭式，mean difference $`=\mu_T-\mu_C`$ | HR、RMST、 $`t^*`$ 时的 survival 都用同一组 posterior draws 算 |
| Current 数据要求 | 每个 arm 的 n 和 events | 每个 arm 的 n、mean、SD | 个体结局数据 |
| External 数据要求 | 一个 external study 的 n 和 events | 一个 external study 的 n、mean、SD | 一个 external study 的个体结局数据 |
| 协变量使用方式 | 不用 | 不用 | 不用 |
| 报告结果与借用诊断量 | Risk difference；另报原文的 prior ESS $`g\,n_H`$ | Mean difference；另报 $`g\,n_H`$ | HR、RMST difference、 $`t^*`$ 时的 survival 差；判定方向用户选（event 是死亡时 HR 小于 1 算好） |

### 4.13 PIP mixture prior

Mixture prior： $`(1-\psi)\times`$ external 部分 $`+\ \psi\times`$ weak 部分。 $`\psi`$ 不是用户填的：取能让 current control 通过 conflict 检查（prior predictive 的 p 值不低于 $`\alpha=0.05`$ ）的最小值，在 0.01 的网格上找；p 值是 Evans–Moshonov 的 prior predictive p 值。没有一个 $`\psi`$ 达到就取 $`\psi=1`$ 并出警告。 $`\psi`$ 越大，越不信 external，借得越少。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 在做（代码在 Sijia 的 pull request 里，还没合并；下表是合并时的写法） | 在做（代码在 Sijia 的 pull request 里，还没合并；下表是合并时的写法） |
| 借用策略 | A，基于边际结局相容性的动态借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ①–⑨ | 情况 ①–⑨ |
| 用什么算 | 我们自己写，Egidi, Pauli & Torelli (2022)；p 值精确算，posterior 闭式，不用 MCMC（两个以上 study 时 MAP 那一步用 RBesT） | 我们自己写，Egidi, Pauli & Torelli (2022)；p 值精确算，posterior 闭式，不用 MCMC（两个以上 study 时 MAP 那一步用 RBesT） |
| 代码 | [PR 3](https://github.com/SteveGaoQX/borrowing-dashboard/pull/3) | [PR 3](https://github.com/SteveGaoQX/borrowing-dashboard/pull/3) |
| 结局模型与借用机制 | $`x_C\sim\text{Bin}(n_C,p_C)`$ ， $`x_T\sim\text{Bin}(n_T,p_T)`$ 。Control 的 prior $`=(1-\psi)\,\pi_H+\psi\,\text{Beta}(1,1)`$ 。一个 study 时 $`\pi_H=\text{Beta}(1+x_H,\ 1+n_H-x_H)`$ ；两个以上 study 时 $`\pi_H`$ 是这些 study 的 MAP prior（RBesT `gMAP`，近似成 Beta 的 mixture）。Posterior 是 mixture 的共轭更新，两部分的权重按各自的 marginal likelihood 更新。Treatment 不借 | $`\bar y_C\sim N(\mu_C,\ s_C^2/n_C)`$ ， $`\bar y_T\sim N(\mu_T,\ s_T^2/n_T)`$ ，SD 当已知。Control 的 prior $`=(1-\psi)\,\pi_H+\psi\,N(\bar y_H,\ \sigma_H^2)`$ 。一个 study 时 $`\pi_H`$ 是 external 的 normal posterior，约 $`N(\bar y_H,\ s_H^2/n_H)`$ ；两个以上 study 时 $`\pi_H`$ 是 MAP prior（RBesT `gMAP`，近似成 normal 的 mixture）。Posterior 是 mixture 的共轭更新。Treatment 不借 |
| $`\psi`$ 和 $`\alpha`$ | $`\psi`$ 在 $`0,0.01,\dots,1`$ 上找。p 值 $`=P\big(m(X)\le m(x_C)\big)`$ ， $`m`$ 是 $`x_C`$ 在这个 mixture prior 下的 prior predictive（external 部分和 weak 部分的 predictive 按 $`1-\psi`$ 、 $`\psi`$ 混合），把 $`X=0,\dots,n_C`$ 全部列出来精确算。 $`\alpha=0.05`$ ，固定不调 | $`\psi`$ 在 $`0,0.01,\dots,1`$ 上找。p 值 $`=P\big(m(Y)\le m(\bar y_C)\big)`$ ， $`m`$ 是 $`\bar y_C`$ 在这个 mixture prior 下的 prior predictive（external 部分和 weak 部分的 predictive 按 $`1-\psi`$ 、 $`\psi`$ 混合），求出 $`m(y)=m(\bar y_C)`$ 的根后精确算。 $`\alpha=0.05`$ ，固定不调 |
| Prior（默认） | Weak 部分 Beta(1,1)；treatment Beta(1,1)；MAP 的 between-study SD $`\tau\sim`$ HalfNormal(1)（logit 尺度） | Weak 部分 $`N(\bar y_H,\ \sigma_H^2)`$ ，约一个病人的信息；treatment $`N(0,(100\sigma_{\text{ref}})^2)`$ ；MAP 的 $`\tau\sim`$ HalfNormal( $`\sigma_H/2`$ ) |
| 符号 | $`x`$ 、 $`n`$ ：events、人数；下标 $`C`$ 、 $`T`$ 、 $`H`$ 是 current control、current treatment、external； $`\pi_H`$ ：external 部分 | $`\bar y`$ 、 $`s`$ 、 $`n`$ ：mean、样本 SD、人数； $`\sigma_H`$ ：external 合起来的 SD； $`\sigma_{\text{ref}}`$ ：current control 的样本 SD； $`\pi_H`$ ：external 部分 |
| 估计与推断 | Control 的 posterior mixture 和 treatment 的 Beta posterior 独立，risk difference $`=p_T-p_C`$ | Control 的 posterior mixture 和 treatment 的 normal posterior 独立，mean difference $`=\mu_T-\mu_C`$ |
| Current 数据要求 | 每个 arm 的 n 和 events | 每个 arm 的 n、mean、SD |
| External 数据要求 | 每个 study 的 n 和 events | 每个 study 的 n、mean、SD |
| 协变量使用方式 | 不用 | 不用 |
| 报告结果与借用诊断量 | Risk difference；另报 $`\psi`$ 、它的 p 值，和 prior ESS 的三种算法（elir、moment、morita） | Mean difference；另报 $`\psi`$ 、它的 p 值，和 prior ESS 的三种算法 |

### 4.14 PS composite likelihood (PSCL)

先用 propensity score 把 external 和 current 对齐，按 PS 分层；每层按 current control 和 external 的 PS 重叠程度分配借多少个 external 病人，一共最多借 $`A`$ 个。借多少不看 outcome，所以属于B。 $`A`$ 必须填。我们直接调用作者的 psrwe。Frequentist，没有 prior。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | B，基于协变量的借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ① | 情况 ① |
| 用什么算 | psrwe 3.2-2（Chen et al. 2020）：`psrwe_est` 估 PS 和分层，`psrwe_borrow` 分配每层借多少，`psrwe_compl` 算估计和 SE | psrwe 3.2-2（Chen et al. 2020）：`psrwe_est`、`psrwe_borrow`、`psrwe_compl`，outcome 设成 continuous |
| 代码 | [16_engine_pscl.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/16_engine_pscl.R) | [16_engine_pscl.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/16_engine_pscl.R) |
| 结局模型与借用机制 | 第一步 PS：logistic regression，outcome 是"在 current trial 里"（current 两个 arm 是 1，external 是 0），全部 covariates 的主效应。按 current 全部病人的 PS 分位数切成 $`S`$ 层；PS 在 current 范围以外的 external 删掉。第二步每层借多少： $`A_s=A\,r_s/\sum_k r_k`$ ， $`r_s`$ 是这一层 current control 和 external control 的 PS 分布重叠系数；不超过这一层的 external 人数，多出来的不再分给别的层；external 不到 10 人的层不借。第三步每层 composite likelihood：external 的 likelihood 取 $`\lambda_s=A_s/n_{Hs}`$ 次方，control 的估计 $`\hat p_{Cs}=(n_{Cs}\bar y_{Cs}+A_s\bar y_{Hs})/(n_{Cs}+A_s)`$ ；treatment 每层只用 current treatment | 第一步 PS：logistic regression（current 是 1，external 是 0，全部 covariates 的主效应），按 current 全部病人的 PS 分位数切 $`S`$ 层，删掉 PS 范围外的 external， $`A_s=A\,r_s/\sum_k r_k`$ ，不超过这一层的 external 人数，external 不到 10 人的层不借。第三步每层 control mean 的估计 $`\hat\mu_{Cs}=(n_{Cs}\bar y_{Cs}+A_s\bar y_{Hs})/(n_{Cs}+A_s)`$ ；treatment 每层只用 current treatment |
| $`A`$ 和层数 | $`A`$ 必须填；Studio 预填 $`\min(\mathrm{round}(0.8\,n_C),\ n_H)`$ ，可改； $`A=0`$ 就是不借。层数 $`S`$ 默认 5，最多 10。实际借的可能少于 $`A`$ （某层借满了就不再分） | $`A`$ 必须填；Studio 预填 $`\min(\mathrm{round}(0.8\,n_C),\ n_H)`$ ，可改； $`A=0`$ 就是不借。层数 $`S`$ 默认 5，最多 10。实际借的可能少于 $`A`$ |
| Prior（默认） | 没有 prior（frequentist） | 没有 prior（frequentist） |
| 符号 | $`\bar y_{Cs}`$ 、 $`\bar y_{Hs}`$ ：第 $`s`$ 层 current control、external control 的 response rate； $`n_{Cs}`$ 、 $`n_{Hs}`$ ：人数； $`A_s`$ ：第 $`s`$ 层借的人数 | $`\bar y_{Cs}`$ 、 $`\bar y_{Hs}`$ ：第 $`s`$ 层 current control、external control 的 mean； $`n_{Cs}`$ 、 $`n_{Hs}`$ ：人数； $`A_s`$ ：第 $`s`$ 层借的人数 |
| 估计与推断 | 整体 control rate 按每层 current control 人数加权，treatment rate 按每层 current treatment 人数加权，risk difference 按每层 current 全部人数加权（psrwe 的做法），所以报的差不一定正好等于两组相减。SE：借了的层用层内 jackknife（PS、分层和 $`A_s`$ 固定），没借的层用 binomial 的 Wald SE；Wald 区间 | 整体 control mean 按每层 current control 人数加权，treatment 按 current treatment 人数加权，mean difference 按每层 current 全部人数加权。SE：借了的层用层内 jackknife，没借的层用样本 SD $`/\sqrt n`$ ；Wald 区间 |
| Current 数据要求 | 两边都要个体结局及个体协变量；external 不到 10 人的层不借；某层没有 current control，或只有 1 个而那层 external 有 10 个以上，就停下，建议少切几层 | 同左；每层至少 2 个 current control |
| External 数据要求 | 个体结局及个体协变量；几个 study 合成一组 | 同左 |
| 协变量使用方式 | [PS] | 同左 |
| 报告结果与借用诊断量 | Risk difference 的估计和置信区间；另报 $`A`$ （要求的和实际借的）和每层的 $`\lambda_s`$ | Mean difference 的估计和置信区间；另报 $`A`$ 和每层的 $`\lambda_s`$ |

### 4.15 PS power prior

和 PSCL 同一组作者、同样的 PS、分层和每层借多少，每层再做 fixed power prior：第 $`s`$ 层 external 的 likelihood 取 $`a_s=\min(1,\ A_s/n_{Hs})`$ 次方，不看 outcome，所以属于B。我们直接调用 psrwe 的 `psrwe_powerp`。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | B，基于协变量的借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ① | 情况 ① |
| 用什么算 | psrwe 3.2-2（Wang et al. 2019、Lu et al. 2022）：`psrwe_est` → `psrwe_borrow` → `psrwe_powerp`（fixed），用 psrwe 自带编译好的 Stan model | psrwe 3.2-2（Wang et al. 2019、Lu et al. 2022）：`psrwe_est` → `psrwe_borrow` → `psrwe_powerp`（fixed），outcome 设成 continuous，用 psrwe 自带编译好的 Stan model |
| 代码 | [35_engine_ps_pp.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_ps_pp.R) | [35_engine_ps_pp.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/35_engine_ps_pp.R) |
| 结局模型与借用机制 | 第一步 PS：logistic regression，current 两个 arm 是 1，external 是 0，全部 covariates 的主效应；按 current 全部病人的 PS 分位数切 $`S`$ 层，删掉 PS 范围外的 external； $`A_s=A\,r_s/\sum_k r_k`$ ， $`r_s`$ 是这一层 current control 和 external control 的 PS 重叠系数，不超过这一层的 external 人数。第二步每层： $`y_{Cs}\sim\text{Bin}(n_{Cs},\theta_s)`$ ；external 以 power prior 进来， $`\theta_s\sim\text{Beta}(1+a_s y_{Hs},\ 1+a_s(n_{Hs}-y_{Hs}))`$ ；各层独立。Treatment 每层同样的 model，不借 | 第一步 PS 和分层：logistic regression，current 两个 arm 是 1，external 是 0，全部 covariates 的主效应；按 current 全部病人的 PS 分位数切 $`S`$ 层，删掉 PS 范围外的 external； $`A_s=A\,r_s/\sum_k r_k`$ ，不超过这一层的 external 人数。第二步每层：current control 每人 $`y_i\sim N(\theta_s,\tau_s^2)`$ ；external 只用这一层的 mean， $`\bar y_{Hs}\sim N(\theta_s,\ s_{Hs}^2/(a_s n_{Hs}))`$ ， $`s_{Hs}`$ 当已知；各层独立。Treatment 每层同样的 model，不借 |
| $`A`$ 和层数 | $`A`$ 必须填； $`A=0`$ 就是不借。层数 $`S`$ 默认 5，最多 10 | $`A`$ 必须填； $`A=0`$ 就是不借。层数 $`S`$ 默认 5，最多 10 |
| Prior（默认） | Control 每层从 Beta(1,1) 起，再乘 external 的 power likelihood；treatment 每层 Beta(1,1) | Control 每层 $`\theta_s`$ 不另加 prior，只有 external 的 power likelihood；current 的 SD $`\tau_s\sim`$ half-Cauchy(0, 2.5)（在 outcome 原单位上）；treatment 每层 $`\theta\sim N(0,1000^2)`$ ，SD 也是 half-Cauchy(0, 2.5) |
| 符号 | $`y_{Cs}`$ 、 $`y_{Hs}`$ ：第 $`s`$ 层 current control、external control 的 events； $`n_{Cs}`$ 、 $`n_{Hs}`$ ：人数； $`a_s`$ ：第 $`s`$ 层的 power | $`\bar y_{Hs}`$ 、 $`s_{Hs}`$ 、 $`n_{Hs}`$ ：第 $`s`$ 层 external control 的 mean、SD、人数； $`\tau_s`$ ：第 $`s`$ 层 current 的 SD； $`a_s`$ ：第 $`s`$ 层的 power |
| 估计与推断 | 每个 posterior draw 上：control 按每层 current control 人数加权，treatment 按每层 current treatment 人数加权，差值按每层 current 全部人数加权（psrwe 的做法），所以报的差不一定正好等于两组相减 | 每个 posterior draw 上：control mean 按每层 current control 人数加权，treatment 按 current treatment 人数加权，mean difference 按每层 current 全部人数加权 |
| Current 数据要求 | 个体结局及个体协变量；**任何一层 external 不到 10 人就停下**（和 PSCL 不同），建议少切几层；每层至少一个 current control（binary 要用 kernel density 算重叠时要两个）和一个 current treatment；每层两边的 PS 要有重叠 | 同左；每层两个 arm 各至少两个病人，outcome 不能全一样 |
| External 数据要求 | 个体结局及个体协变量；几个 study 合成一组 | 同左 |
| 协变量使用方式 | [PS] | 同左 |
| 报告结果与借用诊断量 | Risk difference 的 posterior；另报 $`A`$ （要求的和实际借的）和每层的 $`a_s`$ | Mean difference 的 posterior；另报 $`A`$ 和每层的 $`a_s`$ |

Survival：原文没有（同一组作者的 survival 方法是 PS-stratified Kaplan–Meier）。

### 4.16 PS-SAM

先用 PS 给 external control 加权，得到一个和 current 可比的 external prior；再用 SAM 按 current control 和它差多少决定借多少，所以属于C。我们直接调用作者的 SAMprior。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | C，协变量调整后的结局自适应借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ① | 情况 ① |
| 用什么算 | SAMprior 3.0.0（Zhao et al. 2025）：`PS_prior.beta`（加权）、`SAM_weight`、`SAM_prior`；posterior 用 RBesT `postmix` | SAMprior 3.0.0（Zhao et al. 2025）：`PS_prior.norm`（加权）、`SAM_weight`、`SAM_prior`；posterior 用 RBesT `postmix` |
| 代码 | [24_engine_ps_sam.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/24_engine_ps_sam.R) | [24_engine_ps_sam.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/24_engine_ps_sam.R) |
| 结局模型与借用机制 | 第一步 PS：logistic regression，current control 是 1，external control 是 0，全部 covariates 的主效应（current treatment 不进 PS；几个 external study 合成一组）。PS 不在 trim 范围里的 external 删掉；其余每人权重 $`u_i\propto e_i/(1-e_i)`$ ，缩放到合计等于 Kish 有效人数 $`n^*=(\sum u_i)^2/\sum u_i^2`$ 。第二步 informative 部分 $`\pi_1=\text{Beta}(1+\sum u_iy_i,\ 1+n^*-\sum u_iy_i)`$ ， $`\theta_h`$ 取 $`\pi_1`$ 的 mean。Control 的 prior $`=w\,\pi_1+(1-w)\,\pi_0`$ ， $`w=1/(1+R'/\text{odds})`$ ， $`R'=\max\{L(\theta_h-\delta),L(\theta_h+\delta)\}/L(\theta_h)`$ ， $`L`$ 是 current control 的 binomial likelihood， $`\theta_h\pm\delta`$ 截在 $`[0.01,0.99]`$ ，在 log 尺度上算。再用 current control 更新。Treatment 不借 | 第一步 PS：logistic regression，current control 是 1，external control 是 0，全部 covariates 的主效应（current treatment 不进 PS；几个 external study 合成一组）。PS 不在 trim 范围里的 external 删掉；其余每人权重 $`u_i\propto e_i/(1-e_i)`$ ，缩放到合计等于 $`n^*`$ 。第二步 informative 部分 $`\pi_1=N(\bar y^*,\ s^{*2}/n^*)`$ ， $`\bar y^*`$ 、 $`s^*`$ 是加权的 mean 和 SD， $`\theta_h=\bar y^*`$ 。Control 的 prior $`=w\,\pi_1+(1-w)\,\pi_0`$ ， $`w=1/(1+R'/\text{odds})`$ ， $`R'`$ 是 current control 记录在 $`\theta_h\pm\delta`$ 和 $`\theta_h`$ 下的 likelihood ratio（SD 用 current control 的样本 SD）。再用 current control 的记录更新，SD 取 $`s^*`$ 当已知。Treatment 不借 |
| $`\delta`$ 、odds、trim | $`\delta`$ （rate 的差）必须填，没有默认；prior odds 默认 1（就是 likelihood ratio），小于 1 借得少；trim 默认 [0.1, 0.9] | $`\delta`$ （mean 的差，outcome 原单位）必须填，没有默认；prior odds 默认 1；trim 默认 [0.1, 0.9] |
| Prior（默认） | Vague 部分 $`\pi_0=\text{Beta}(1,1)`$ ；treatment Beta(1,1) | Vague 部分 $`\pi_0=N(\theta_h,\ s^{*2})`$ ，约一个 external 病人的信息；treatment $`N(0,(100\sigma_{\text{ref}})^2)`$ ， $`\sigma_{\text{ref}}`$ 是 current control 的样本 SD |
| 符号 | $`e_i`$ ：第 $`i`$ 个 external 病人的 PS； $`u_i`$ ：它的权重； $`y_i`$ ：它的 outcome（0/1）； $`w`$ ：informative 部分的权重 | $`e_i`$ 、 $`u_i`$ ：PS 和权重； $`\bar y^*`$ 、 $`s^*`$ ：加权以后 external 的 mean、SD； $`w`$ ：informative 部分的权重 |
| 估计与推断 | Control 的 posterior mixture 和 treatment 的 Beta posterior 独立，risk difference $`=p_T-p_C`$ | Control 的 posterior mixture 和 treatment 的 normal posterior 独立，mean difference $`=\mu_T-\mu_C`$ |
| Current 数据要求 | 个体结局及个体协变量（current treatment 也要上传，虽然不进 PS） | 同左 |
| External 数据要求 | 个体结局及个体协变量 | 同左 |
| 协变量使用方式 | [PS] | 同左 |
| 报告结果与借用诊断量 | Risk difference；另报 $`w`$ 、 $`n^*`$ 和 prior ESS 的三种算法（elir、moment、morita） | Mean difference；另报 $`w`$ 、 $`n^*`$ 和 prior ESS 的三种算法（以 $`s^*`$ 为单位） |

### 4.17 PS-stratified Kaplan–Meier

Survival 上和 PSCL 同样的 PS、分层和每层借多少，每层 control 用加权的 Kaplan–Meier，不假设 hazard 的形状。借用人数 $`A`$ 和比较的时间点 $`\tau`$ 都必须填。Frequentist，没有 prior。

| | Survival |
|---|---|
| 实现状态 | 已实现 |
| 借用策略 | B，基于协变量的借用 |
| 适用的数据情况（第 2 节） | 情况 ① |
| 用什么算 | Chen et al. (2024)。psrwe 3.2-2 做 PS、分层和每层借多少；加权 KM、三个统计量和 jackknife SE 我们自己算，和 psrwe 的 `sjk` 对过 |
| 代码 | [33_engine_pskm.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/33_engine_pskm.R) |
| 结局模型与借用机制 | 第一步 PS：logistic regression，current 两个 arm 是 1，external 是 0，全部 covariates 的主效应；按 current 全部病人的 PS 分位数切 $`S`$ 层；PS 在 current 范围以外的 external 删掉。第二步每层借多少： $`A_k=A\,r_k/\sum_j r_j`$ ， $`r_k`$ 是这一层 current control 和 external control 的 PS 重叠系数，不超过这一层的 external 人数；external 不到 10 人的层不借。第三步第 $`k`$ 层 control 的曲线是 current control（每人权重 1）加 external control（每人权重 $`\lambda_k=A_k/n_{Hk}`$ ）的加权 Kaplan–Meier；treatment 的曲线只用 current treatment 的 Kaplan–Meier |
| $`A`$ 、 $`\tau`$ 和层数 | $`A`$ 必须填，Studio 预填 $`\min(\mathrm{round}(0.8\,n_C),\ n_H)`$ ，可改； $`\tau`$ 必须填，没有默认；层数 $`S`$ 默认 5，最多 10；检验默认 one-sided 0.025，可选 two-sided 0.05 |
| Prior（默认） | 没有 prior（frequentist） |
| 符号 | $`S_{Tk}(t)`$ 、 $`S_{Ck}(t)`$ ：第 $`k`$ 层 treatment、control 的 survival 曲线； $`n_k`$ ：第 $`k`$ 层 current 全部人数， $`n`$ 是合计； $`\tau`$ ：比较的时间点 |
| 估计与推断 | 每层算 $`S_{Tk}(\tau)-S_{Ck}(\tau)`$ 、到 $`\tau`$ 的 RMST 差 $`\int_0^\tau(S_{Tk}-S_{Ck})\,dt`$ 、分层 log-rank 的 O − E（到 $`\tau`$ ）；按 $`n_k/n`$ 加权合起来，每个 arm 自己的数也用同样的权重，所以差值正好等于两组相减。SE 用原文的 jackknife（每次删一个留下的病人，分层和 $`A_k`$ 固定）；Wald 区间和 z 检验 |
| Current 数据要求 | 个体结局及个体协变量；每层 current 两个 arm 各至少 2 人； $`\tau`$ 不能超过两个 arm 里较短的最长随访 |
| External 数据要求 | 每个 external study 都要个体结局及个体协变量 |
| 协变量使用方式 | [PS] |
| 报告结果与借用诊断量 | 到 $`\tau`$ 的 RMST difference、 $`\tau`$ 时的 survival 差、分层 log-rank；和别的方法比时用 RMST difference；不报 HR；另报 $`A`$ （要求的和实际借的）和每层的 $`\lambda_k`$ |

### 4.18 PS commensurate

两步。第一步用 PS 给 external control 加权（默认），或者做 matching。第二步用 commensurate prior 按 outcome 的差异决定借多少：current control 的参数以 external 的为中心，两边越像借得越多， $`\tau`$ 的 prior 默认 binary Gamma(1, 1)、survival Gamma(0.01, 0.01)。所以属于C。原文只有 binary；survival 照 psborrow2 的 PS 加权 survival 例子做。两个 endpoint 的 outcome model 都不放 covariates，covariates 只进 PS。

| | Binary | Survival |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | C，协变量调整后的结局自适应借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ① | 情况 ① |
| 用什么算 | 第一步：glm 算 PS，matching 用 MatchIt 的 optimal matching（照作者代码）。第二步：直接调用 psborrow2 0.0.5.1 的 hierarchical commensurate prior，要 CmdStan | 第一步：glm 算 PS，matching 用 MatchIt 的 optimal matching。第二步：直接调用 psborrow2 0.0.5.1 的 survival model（照 psborrow2 的 PS 加权 survival 例子），要 CmdStan |
| 代码 | [36_engine_ps_commensurate.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/36_engine_ps_commensurate.R) | [37_engine_ps_commensurate_survival.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/37_engine_ps_commensurate_survival.R) |
| 第一步（PS） | PS $`e_i`$ ：current 全部病人（两个 arm）对 external control，所有 covariates 的 main-effects logistic regression。加权（默认）：每个 external 的权重 $`u_i\propto e_i/(1-e_i)`$ ，缩放到合计等于 external 人数，也可以选缩放到 Kish 有效人数。Matching：current 每个病人 1:1 配一个 external，再按 seed 随机留 $`n_T-n_C`$ 个，每人权重 1。Current 病人权重都是 1 | PS $`e_i`$ ：current 全部病人（两个 arm）对 external control，所有 covariates 的 main-effects logistic regression。加权（默认）：每个 external 的权重 $`u_i\propto e_i/(1-e_i)`$ ，缩放到合计等于 external 人数，也可以选缩放到 Kish 有效人数。Matching：current 每个病人 1:1 配一个 external，再按 seed 随机留 $`n_T-n_C`$ 个，每人权重 1。Current 病人权重都是 1 |
| 结局模型与借用机制（第二步） | 每个病人一行： $`y_i\sim\text{Bernoulli}(p_i)`$ ；current 病人 $`\mathrm{logit}\,p_i=\alpha_{\text{cur}}+\beta z_i`$ ，external control $`\mathrm{logit}\,p_i=\alpha_{\text{ext}}`$ ； $`\alpha_{\text{cur}}\sim N(\alpha_{\text{ext}},1/\tau)`$ 。每个病人的 log-likelihood 乘他的权重 | 每个病人一行，log-likelihood 乘他的权重。默认 piecewise exponential：时间按上传数据的切点分段，最后一个切点以后算 censored；每段 current control 和 external control 各一个 log hazard， $`\theta_{\text{cur},k}\sim N(\theta_{\text{ext},k},1/\tau)`$ ，所有段共用一个 $`\tau`$ ；treatment hazard $`=`$ current control hazard $`\times e^{\beta}`$ （PH）。也可以选 exponential（每个来源一个常数 hazard）或 Weibull PH（所有人共用一个 shape） |
| 借用机制与参数 | $`\tau`$ 和数据一起估：两边 control 越像， $`\tau`$ 越大，借得越多。External 最多算多少人由第一步的权重合计定 | $`\tau`$ 和数据一起估：两边 control 越像， $`\tau`$ 越大，借得越多。External 最多算多少人由第一步的权重合计定 |
| Prior（默认） | $`\tau\sim`$ Gamma(1, 1)（原文的 $`\sigma^2\sim`$ IG(1, 1)）； $`\alpha_{\text{ext}}\sim N(0,100^2)`$ ； $`\beta\sim N(0,100^2)`$ | $`\tau\sim`$ Gamma(0.01, 0.01)（psborrow2 PS 加权 survival 例子的值）；每段 $`\theta_{\text{ext},k}\sim N(0,10^2)`$ ； $`\beta\sim N(0,10^2)`$ ；Weibull 的 shape $`\sim`$ Exponential(rate $`10^{-4}`$ ) |
| 符号 | $`z_i`$ ：treatment 是 1，control 是 0。 $`\alpha_{\text{cur}}`$ 、 $`\alpha_{\text{ext}}`$ ：current、external control 的 log odds。 $`\beta`$ ：treatment 的 log odds ratio。 $`\tau`$ ：两边 control log odds 允许差多少的 precision | $`\theta_{\text{cur},k}`$ 、 $`\theta_{\text{ext},k}`$ ：第 $`k`$ 段 current、external control 的 log hazard。 $`\beta`$ ：log HR。 $`\tau`$ ：两边 control log hazard 允许差多少的 precision |
| 估计与推断 | 每个 draw 上 $`p_C=\mathrm{logit}^{-1}(\alpha_{\text{cur}})`$ ， $`p_T=\mathrm{logit}^{-1}(\alpha_{\text{cur}}+\beta)`$ ，risk difference $`=p_T-p_C`$ | Log HR 就是 $`\beta`$ ； $`t^*`$ 时的 survival 和 RMST 用同一组 draws 的 current control hazard 和 $`e^{\beta}`$ 算 |
| Current 数据要求 | 个体结局及个体协变量；PS 把 current 和 external 完全分开（两组 PS 范围不重叠，或有人 PS 是 0 或 1）时停下；matching 要 $`n_T\gt n_C`$ | 同左；time 0 就有 event 时停下 |
| External 数据要求 | 个体结局及个体协变量，几个 study 合成一份；matching 要 external 至少 $`n_T+n_C`$ 人 | 同左；piecewise exponential 至少两段，最后一段不能没人 |
| 协变量使用方式 | [PS]，只进 PS，不进 outcome model | 同左 |
| 报告结果与借用诊断量 | Risk difference；不报 prior ESS | Log HR、RMST difference、每个 arm 在 $`t^*`$ 时的 survival，都来自同一次 fit；不报 prior ESS |

Continuous 不做（原文没有）。

### 4.19 srEC（selective borrowing）

按病人挑 external：给每个 external control 估一个 bias，用 adaptive lasso 压，只借 bias 被压到 0 的人；没被借的 external 仍然进 PS 和 outcome model 的拟合。估的是 trial 人群的 treatment effect，frequentist。没有"借多少"的参数。我们直接调用作者的 package SelectiveIntegrative，属于C。

| | Continuous | Survival |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | C，协变量调整后的结局自适应借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ① | 情况 ① |
| 用什么算 | 直接调用 SelectiveIntegrative 2.0.1 的 `srEC()`（Gao et al., Biometrika 2025），outcome model 用 glm；SE 用论文公式 (4)，package 省掉的一项我们补回了（package 本身没改） | 直接调用 SelectiveIntegrative 2.0.1 的 `srEC_Surv()`（Gao et al., ICML 2025）；package 不给 SE，我们照论文用 bootstrap |
| 代码 | [34_engine_srec.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/34_engine_srec.R) | [34_engine_srec.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/34_engine_srec.R) |
| 结局模型与借用机制 | 三步。(1) 只用 trial 的 doubly robust 估计（AIPW）：outcome regression（glm）加 treatment 的 PS。(2) 用 calibration weights 把 external control 调到 trial 的 covariate 分布，加进来（ACW）。(3) 每个 external control 估一个 bias：他的 outcome 和 trial 的 outcome model 预测值的差；adaptive lasso 把可比的人的 bias 压到正好 0，只有这些人进最后的估计。一个都不留时就是只用 trial 的 AIPW。所有 covariates 以 main effect 进每个 model | 三步，和 continuous 同样的思路换成 survival：trial 对 external 一个 logistic PS，treatment 一个 logistic PS；event time 和 censoring time 各一个 Cox model；每个 external control 估一个 bias，adaptive lasso 把可比的人的 bias 压到 0，只有这些人进最后的估计。Treatment effect 不要求 PH。所有 covariates 以 main effect 进每个 model |
| 关键参数 | 没有"借多少"的参数：借谁由 adaptive lasso 定，它的调节参数用 package 的默认 | 没有"借多少"的参数：借谁由 adaptive lasso 定，它的调节参数用 package 的默认。n_grid 默认 10：RMST 把 0 到 $`t^*`$ 分成 10 段（11 个点）用梯形法算 |
| Prior（默认） | 没有 prior（frequentist） | 没有 prior（frequentist） |
| 符号 | AIPW：只用 trial 的 augmented inverse probability weighting 估计；ACW：加了 external control 的 augmented calibration weighting 估计 | 符号和 continuous 一样； $`t^*`$ ：报 RMST 的时间点 |
| 估计与推断 | Mean difference 是第 (3) 步的 selective 估计。SE 默认用论文公式 (4)，把选中的人当固定；可选 bootstrap：treatment、trial control、external control 分别重抽，整个拟合连选人一起重做，默认 100 次。给 confidence interval；decision rule 用 one-sided Wald | $`t^*`$ 处的 RMST difference 是 selective 估计。SE 用 bootstrap：trial、external 分别重抽，整个拟合重做，默认 50 次。给 confidence interval；decision rule 用 one-sided Wald |
| Current 数据要求 | 个体结局及数值型个体协变量 | 个体结局及至少两个数值型个体协变量； $`t^*`$ 不能超过两个 current arm 里较短的最长随访；第一个时间点 $`t^*/n_{\text{grid}}`$ （默认 $`t^*/10`$ ）早于最早的随访时间时停下 |
| External 数据要求 | 个体结局及个体协变量；只收一个 external study | 个体结局及个体协变量；几个 external study 合成一份 |
| 协变量使用方式 | [doubly robust] | 同左 |
| 报告结果与借用诊断量 | Mean difference、借了几个 external；旁边列只用 trial 的 AIPW 和全借的 ACW | $`t^*`$ 处的 RMST difference、借了几个 external；不报 HR；旁边列只用 trial 的 AIPW 和全借的 ACW |

Binary 不做（论文和 package 都没有）。

### 4.20 Case-weighted power prior

按病人打折：用 trial 的数据预测每个 external control 的 outcome，看他在预测分布里反不反常（Box p 值），越反常权重越小，再做每人一个权重的 power prior。预测用了 covariates，所以属于C。Continuous 没有可调的参数；survival 的收缩和整体打折参数默认 $`p=1.5`$ 、 $`c=0.5`$ 、 $`q=20`$ 。原文和作者代码只有 survival；continuous 版直接调用 RWD_lang 项目里的代码。

| | Continuous | Survival |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | C，协变量调整后的结局自适应借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ① | 情况 ① |
| 用什么算 | RWD_lang 项目的代码（Stan 部分改成接受 covariate 矩阵）：Gibbs sampler 拟合 trial control、算 Box p 值；rstan 拟合加权的 linear model | 我们改过的 `fit_adaptive_ph()`（Kwiatkowski et al. 2024 的 model），frequentist |
| 代码 | [38_engine_cwpp_continuous.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/38_engine_cwpp_continuous.R) | [38_engine_cwpp.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/38_engine_cwpp.R) |
| 结局模型与借用机制 | 第一步只用 trial control 拟合 $`y_i=\beta_0+x_i^\top\beta+\varepsilon_i`$ ， $`\varepsilon_i\sim N(0,\sigma^2)`$ ，Gibbs 抽 400 个 draws。每个 external control 的权重 $`a_i`$ = 他的 outcome 在 $`N(\beta_0+x_i^\top\beta,\sigma^2)`$ 下的 Box p 值（每个 draw 抽 100 个预测值算），在 400 个 draws 上平均；不往 0.5 收缩，也不整体打折。第二步拟合 $`y_i\sim N(\beta_0+\theta z_i+x_i^\top\beta,\ \sigma^2)`$ ，log-likelihood $`=\sum_i w_i\log\phi(y_i;\beta_0+\theta z_i+x_i^\top\beta,\sigma)`$ ，trial 病人 $`w_i=1`$ ，external control $`w_i=a_i`$ ； $`\sigma`$ 那部分也乘权重 | PH，分段常数 baseline：第 $`k`$ 段 $`h_i(t)=\lambda_k\exp(\theta z_i+x_i^\top\beta)`$ 。Event model 用 trial 两个 arm 拟合；censoring model（分段常数 hazard）用 external 拟合。每个 external control 每段一个原始权重 $`a_{jk}`$ = Box p 值：他在这段观察到的时间（event 或 censoring）在预测分布里有多反常，在 n_param_draws 个参数 draw 上平均。再收缩、整体打折： $`h_{jk}=f_p(a_{jk})\,g(\bar A)`$ ， $`f_p(a)=\{\mathrm{sgn}(a-\tfrac12)\,\lvert 2(a-\tfrac12)\rvert^p+1\}/2`$ ， $`g(\bar A)=1/\{1+e^{-q(\bar A-c)}\}`$ 。最后拟合加权的 Poisson GLM（每人每段一行），trial 每行权重 1，external 每行乘 $`h_{jk}`$ |
| 关键参数 | 没有可调的参数 | $`p`$ 默认 1.5（越大越往 0.5 收）； $`c`$ 默认 0.5、 $`q`$ 默认 20（ $`\bar A`$ 低于 $`c`$ 时整体打折， $`q`$ 管多陡）；n_param_draws 默认 5；切点默认一个，在 external censoring 时间的中位数，event 和 censoring model 共用，也可以自己给 |
| Prior（默认） | 第一步： $`\beta\sim N(0,10^6 I)`$ ， $`1/\sigma^2\sim`$ Gamma(1, 1)。第二步：系数 $`N(0,1000^2)`$ ， $`\sigma\sim`$ half-Cauchy(0, 1000) | 没有 prior（frequentist） |
| 符号 | $`z_i`$ ：treatment 是 1，control 是 0； $`x_i`$ ：covariates； $`\theta`$ ：mean difference； $`\phi`$ ：normal density | $`\lambda_k`$ ：第 $`k`$ 段的 baseline hazard； $`\theta`$ ：conditional log HR； $`\bar A`$ ：全部原始权重的平均 |
| 估计与推断 | $`\theta`$ 的 posterior 就是 mean difference：Stan 一条链，3,000 次 warmup，共 5,000 次，每 10 次留 1 个，共 200 个 draws；credible interval 和 decision probability 从 draws 算 | Log HR 是加权 GLM 的 treatment 系数，SE 是 model-based（权重当固定）；RMST 在 trial 人群上标准化，SE 用 bootstrap：treatment、trial control、external control 分别重抽，整个拟合连权重一起重做，默认 100 次。给 confidence interval；decision rule 用 one-sided Wald |
| Current 数据要求 | 个体结局及数值型个体协变量；trial control 人数要多于系数个数，covariates 在 trial control 里不能共线 | 个体结局及数值型个体协变量；trial control 要有 event； $`t^*`$ 不能超过两个 current arm 里较短的最长随访 |
| External 数据要求 | 个体结局及个体协变量；几个 study 合成一份 | 个体结局及个体协变量，几个 study 合成一份；external censoring 至少 5 次；external 随访到的每一段都要有 external censoring，否则停下 |
| 协变量使用方式 | [regression] | 同左 |
| 报告结果与借用诊断量 | Mean difference；另报 external 病人权重 $`a_i`$ 的平均 | Conditional log HR（调整过 covariates，只和别的方法调整 covariates 时的 log HR 可比）；RMST difference |

Binary 不做（论文和作者代码都没有）。

### 4.21 Tan two-step

第一步只用 control，估 external 对 trial control 的 log HR，得到所有 external control 共用的一个权重；第二步全部病人一起做加权的 Cox。权重 $`w=\exp(-c\,\lvert\hat\beta_{\text{ext}}\rvert)`$ ， $`c`$ 默认 8.25。不看 covariates：假设 external 已经和 trial 可比（论文先做 matching，Studio 不做）。属于A。

| | Survival |
|---|---|
| 实现状态 | 已实现 |
| 借用策略 | A，基于边际结局相容性的动态借用 |
| 适用的数据情况（第 2 节） | 情况 ①、②、④、⑤ |
| 用什么算 | 我们的 `TAN_method()`，两步都直接调用 `survival::coxph`（Tan et al. 2022 没有发代码；论文模拟用 exponential，我们用 Cox） |
| 代码 | [37_engine_tan.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/37_engine_tan.R) |
| 结局模型与借用机制 | 第一步只用 control：`coxph(Surv(time, event) ~ E)`，external control $`E=1`$ ，trial control $`E=0`$ ，得到 $`\hat\beta_{\text{ext}}`$ （external 对 trial control 的 log HR）；每个 external control 的权重 $`w=\exp(-c\,\lvert\hat\beta_{\text{ext}}\rvert)`$ 。第二步全部病人：`coxph(Surv(time, event) ~ Z, weights)`，trial 病人权重 1，external control 权重 $`w`$ 。几个 external study 合成一组，共用一个 $`w`$ |
| 关键参数 | $`c`$ 默认 8.25（论文按它自己的设计模拟出来的值；用的人应该按自己的设计模拟定）。 $`c`$ 越大，同样的差借得越少； $`c=0`$ 就是全借 |
| Prior（默认） | 没有 prior（frequentist） |
| 符号 | $`Z`$ ：treatment 是 1，control 是 0； $`E`$ ：external control 是 1； $`w`$ ：1 是全借，0 是不借 |
| 估计与推断 | Log HR 是第二步 $`Z`$ 的系数，SE 用 coxph 的 robust（sandwich）SE， $`w`$ 当固定；decision rule 用 one-sided Wald。RMST difference 从第二步的拟合在 $`t^*`$ 处算，SE 用 bootstrap：treatment、trial control、external control 各自重抽，两步都重做，默认 100 次 |
| Current 数据要求 | 个体结局数据，有 covariates 也不用； $`t^*`$ 不能超过两个 current arm 里较短的最长随访 |
| External 数据要求 | 个体结局数据，因为 Cox 要每个病人的 time 和 event；几个 study 合成一组 |
| 协变量使用方式 | 不用 |
| 报告结果与借用诊断量 | Log HR、RMST difference、权重 $`w`$ 和 $`\lvert\hat\beta_{\text{ext}}\rvert`$ |

### 4.22 LEAP

按病人判断：每个 external 病人以概率 $`\gamma`$ 和 current 是同一类人（共用回归系数），否则属于另一类； $`\gamma`$ 和数据一起估，上限默认 $`\min((n_T+n_C)/n_H,1)`$ 。我们直接调用 hdbayes 的 `glm.leap` 算，属于C。

为什么一定要个体结局及个体协变量：binary 没有 covariates 时，两个 Bernoulli 混在一起还是一个 Bernoulli，数据分不出 $`\gamma`$ 和另一类的 rate；continuous 只有 mean 和 SD 时，还原不出每个人在两类之间的 mixture likelihood。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 已实现 | 已实现 |
| 借用策略 | C，协变量调整后的结局自适应借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况 ① | 情况 ① |
| 用什么算 | hdbayes 0.2.0 `glm.leap`（Alt et al. 2024，两类），要 CmdStan | hdbayes 0.2.0 `glm.leap`（Alt et al. 2024，两类），要 CmdStan |
| 代码 | [40_engine_leap.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/40_engine_leap.R) | [40_engine_leap.R](https://github.com/SteveGaoQX/borrowing-dashboard/blob/main/engines/R/40_engine_leap.R) |
| 结局模型与借用机制 | 每个病人一行，logistic regression。第一类： $`\mathrm{logit}\,p_i=\alpha_1+\delta z_i+x_i^\top\beta_1`$ ；第二类： $`\mathrm{logit}\,p_i=\alpha_2+\delta_2 z_i+x_i^\top\beta_2`$ 。Current 病人都在第一类。External 病人都是 control（ $`z_i=0`$ ），每人以概率 $`\gamma`$ 属于第一类、 $`1-\gamma`$ 属于第二类：likelihood $`=\prod_{\text{current}}f(y_i\mid\theta_1)\prod_{\text{historical}}[\gamma f(y_i\mid\theta_1)+(1-\gamma)f(y_i\mid\theta_2)]`$ 。几个 external study 合成一份，共用一个 $`\gamma`$ | 每个病人一行，linear regression。第一类： $`y_i\sim N(\alpha_1+\delta z_i+x_i^\top\beta_1,\ \sigma_1^2)`$ ；第二类： $`y_i\sim N(\alpha_2+\delta_2 z_i+x_i^\top\beta_2,\ \sigma_2^2)`$ 。Current 病人都在第一类。External 病人都是 control，每人以概率 $`\gamma`$ 属于第一类（和 current 共用系数和 variance）、 $`1-\gamma`$ 属于第二类，likelihood 和 binary 一样是两类的 mixture。Outcome 先按全部记录的 mean 和 SD 标准化，结果换回原单位。几个 external study 合成一份，共用一个 $`\gamma`$ |
| 关键参数 | $`\gamma`$ 和数据一起估。上限默认 $`\min(n/n_H,1)`$ ， $`n=n_T+n_C`$ ，保证 $`\gamma n_H`$ 不超过 current 人数；也可以填 (0, 1] 的一个数 | $`\gamma`$ 和数据一起估。上限默认 $`\min(n/n_H,1)`$ ， $`n=n_T+n_C`$ ，保证 $`\gamma n_H`$ 不超过 current 人数；也可以填 (0, 1] 的一个数 |
| Prior（默认） | $`\gamma\sim`$ Beta(1, 1)，截在 [0, 上限]；两类的 intercept、treatment 系数和 covariates 系数都是 $`N(0,10^2)`$ | $`\gamma\sim`$ Beta(1, 1)，截在 [0, 上限]；两类的系数都是 $`N(0,10^2)`$ ；每类的 variance $`\sim`$ half-normal(0, 10)（标准化以后的单位） |
| 符号 | $`z_i`$ ：treatment 是 1，control 是 0。 $`x_i`$ ：covariates，在全部记录上减平均、除以 SD。 $`\theta_1=(\alpha_1,\delta,\beta_1)`$ ：第一类的系数； $`\theta_2`$ ：第二类的。 $`\delta`$ ：treatment 的 log odds ratio。 $`n_H`$ ：external 人数 | $`z_i`$ 、 $`x_i`$ 、 $`\theta_1`$ 、 $`\theta_2`$ 、 $`n_H`$ 的意思和 binary 一样； $`\delta`$ ：mean difference（标准化以后的单位） |
| 估计与推断 | 每个 draw 上用第一类的系数，把 current 每个病人的 $`z`$ 分别设成 1 和 0 算 $`p`$ ，在 current 全部病人上平均，得到 $`p_T`$ 、 $`p_C`$ 和 risk difference。另报 $`\gamma`$ 的 posterior 和 $`\gamma n_H`$ ：混合权重换算成的人数，不是 external 里预期有多少人属于第一类 | 每个 draw 上用第一类的系数算 current 全部病人的平均，mean difference 换回原单位就是 $`\delta\times`$ outcome 的 SD。另报 $`\gamma`$ 的 posterior 和 $`\gamma n_H`$ |
| Current 数据要求 | 个体结局及至少一个个体协变量 | 个体结局及至少一个个体协变量 |
| External 数据要求 | 个体结局及与 current 一致的个体协变量，其中至少一个在 external 病人里不只两个取值（比如年龄）；都要是 control；几个 study 合成一份 | 个体结局及与 current 一致的个体协变量；都要是 control；几个 study 合成一份 |
| 协变量使用方式 | [regression] | 同左 |
| 报告结果与借用诊断量 | Risk difference、 $`\gamma`$ 、 $`\gamma n_H`$ ；不报 prior ESS | Mean difference、 $`\gamma`$ 、 $`\gamma n_H`$ ；不报 prior ESS |

### 4.23 BASIS（survival，用汇总协变量）

Lang et al. 的方法。External 只有汇总结局数据和汇总协变量，也能先调整 covariates，再看两边还差多少。分三步：

1. **调整 协变量分布差异**：给 current control 的病人加权，让他们的 covariates 平均值等于 external 的汇总协变量。用加权前后 hazard 的比值估计 协变量分布差异 带来的变化，再用它把 external 每段的 hazard 调到 current 人群。
2. **看 调整后结局差异度**：比较调整后的 external 和 current control，RMST 还差多少。差得越多，权重 $`w`$ 越小。
3. **借**：把调整后的 external likelihood 取 $`w`$ 次方，和 current control 合在一起。

借多少看的是调整以后的差，所以属于C。

| | Survival |
|---|---|
| 实现状态 | 候选、未实现 |
| 借用策略 | C，协变量调整后的结局自适应借用 |
| 适用的数据情况（第 2 节） | 情况 ⑩ |
| 结局模型与借用机制 | 每个 arm 是 piecewise exponential，各段 hazard 分开估，不假设 PH。<br>(1) 权重 $`q_i\gt 0`$ 、 $`\sum_i q_i=1`$ ：在 $`\sum_i q_i h(x_i)=m_H`$ 的条件下，离等权重最近的一组（entropy calibration）。<br>(2) $`\alpha_k=\hat\lambda_{Ck}/\hat\lambda_{Ck}^{\text{cal}}`$ ， $`\hat\lambda_{Ck}=r_{Ck}/E_{Ck}`$ 是 current control 第 $`k`$ 段原来的 hazard， $`\hat\lambda_{Ck}^{\text{cal}}`$ 是加权后的；调整后的 external hazard 是 $`\alpha_k\hat\lambda_{Hk}`$ 。<br>(3) $`d=\text{RMST}(\alpha\hat\lambda_H)-\text{RMST}(\hat\lambda_C)`$ ， $`w=c\exp\{-(\lvert d\rvert/\rho)^\kappa\}`$ ，各段共用一个 $`w`$ 。<br>(4) $`\lambda_{Ck}\sim\text{Gamma}(a_0+r_{Ck}+w\,r_{Hk},\ b_0+E_{Ck}+w\,E_{Hk}/\alpha_k)`$ ； $`\lambda_{Tk}\sim\text{Gamma}(a_0+r_{Tk},\ b_0+E_{Tk})`$ ，treatment 不借 |
| 借用机制与参数 | $`w`$ 由 $`d`$ 算出来。 $`c`$ 是上限（ $`d=0`$ 时 $`w=c`$ ）； $`\rho`$ 是 $`w`$ 降到 $`c/e`$ 时的 $`\lvert d\rvert`$ ； $`\kappa\ge2`$ 管降得多陡。三个都要事先定。论文模拟用 $`c=1`$ 、 $`\rho=1.2`$ 个月、 $`\kappa=4`$ ；实例的 $`\rho=0.50`$ 个月，其余相同 |
| Prior（论文） | 每段 hazard $`\sim`$ Gamma(0.001, 0.001)（shape、rate） |
| 符号 | $`r`$ 、 $`E`$ ：每段的 events 和 exposure；下标 $`C`$ 、 $`T`$ 、 $`H`$ 是 current control、current treatment、external； $`h(x_i)`$ ：第 $`i`$ 个病人的 covariates（连续的取数值，分类的取 0/1）； $`m_H`$ ：external 的汇总协变量； $`\alpha_k\lt 1`$ 是把 external 的 hazard 调低 |
| 估计与推断 | $`\alpha_k`$ 的不确定性用 Bayesian bootstrap 算：每次重新加权，得到一组 $`\alpha_k`$ 、 $`d`$ 、 $`w`$ ，再抽 hazard 算 RMST；所有 draws 合起来就是 posterior。RMST difference $`=\text{RMST}_T-\text{RMST}_C`$ ；大于 0 的 posterior 概率超过事先定的门槛就算有效 |
| Current 数据要求 | 个体结局及个体协变量；每一段都要有 current control 的 event |
| External 数据要求 | 每段 events 和 exposure，加汇总协变量的平均值或比例；一个 study。论文的 events 和 exposure 来自从 KM 曲线重建的 time 和 event |
| 协变量使用方式 | [calibration] |
| 什么时候不借 | 加权对不上汇总协变量（比如两边病人差太远），或者某一段没有 current control 的 event，就只用 current |
| 报告结果与借用诊断量 | RMST difference、权重 $`w`$ ；不报 HR |

### 4.24 CARB（binary、continuous，用汇总协变量）

Liang et al. 的方法。先看两边的 covariates 差多少，再看两边 control 的 outcome 差多少，但 outcome 没有按 covariates 调整。分三步：

1. **看 协变量分布差异**：在汇总协变量里找两边差得最多的那个 covariate，它的 standardized mean difference 记作 $`D`$ 。
2. **定一开始愿意借多少**： $`D`$ 越大，一开始认为"两边 control 的 outcome 相同"的概率 $`\pi`$ 越小。这一步不看 outcome。
3. **看 边际结局差异度**：用 current control 的 outcome 更新这个概率，两边 outcome 越像，概率一般越大。最后把"借"和"不借"两种结果按更新后的概率加权平均。

Covariates 只影响第 2 步的概率，不用来调整 outcome，所以属于D。

| | Binary | Continuous |
|---|---|---|
| 实现状态 | 候选、未实现 | 候选、未实现 |
| 借用策略 | D，协变量信息辅助的结局自适应借用 | 同左 |
| 适用的数据情况（第 2 节） | 情况⑩；统计上也可用 current 与 external 均只有所需汇总结局及汇总协变量的组合（未单独编号）。若两边均有可关联的个体结局与个体协变量（①），论文先做 PS weighting 的 CARB 变体属于 C 类 | 同左 |
| 一开始愿意借多少 | $`D=\max_k\lvert \bar x_{Hk}-\bar x_{Ck}\rvert\big/\sqrt{(v_{Hk}+v_{Ck})/2}`$ ， $`\pi=1/\{1+\exp(a+bD)\}`$ | 同左 |
| 结局模型与借用机制 | 一个 external study 时有两个 model。<br>借： $`\theta_C\sim\text{Beta}(\alpha_0+y_H,\ \beta_0+n_H-y_H)`$ ，prior 概率 $`\pi`$ 。<br>不借： $`\theta_C\sim\text{Beta}(\alpha_0,\beta_0)`$ ，prior 概率 $`1-\pi`$ 。<br> $`y_C\sim\text{Bin}(n_C,\theta_C)`$ 。每个 model 的 posterior 概率 $`\propto`$ prior 概率 $`\times`$ current control 的 marginal likelihood，后者 $`\propto B(\alpha+y_C,\ \beta+n_C-y_C)/B(\alpha,\beta)`$ ， $`\alpha`$ 、 $`\beta`$ 是这个 model 的 Beta prior 的参数。Treatment 不借 | 同样是借和不借两个 model。 $`y_i\sim N(\theta_C,\sigma^2)`$ ， $`\sigma^2`$ 未知， $`(\theta_C,\sigma^2)`$ 用 normal-inverse-gamma prior；"借"的 model 先用 external 的 n、mean、variance 更新 prior，"不借"的不更新。Posterior 概率 $`\propto`$ prior 概率 $`\times`$ current control 的 marginal likelihood，有闭式 |
| 借用机制与参数 | 用户填三个数： $`\pi(0)`$ 是汇总协变量里的 covariates 完全一样时的概率； $`D^*`$ 和 $`\epsilon`$ 是差到 $`D^*`$ 时概率降到 $`\epsilon`$ 。 $`a`$ 、 $`b`$ 由它们算出来。论文例子用 0.5、1、0.01： $`D=0`$ 、0.32、0.61 时 $`\pi`$ 约是 0.50、0.19、0.06。然后由 outcome 更新 | 同左 |
| External 的人数 | external 无个体层数据时，每个 study 的 $`n_H`$ 最多算到 $`n_C`$ ，超过就按比例缩小，rate 不变 | external 无个体层数据时，每个 study 的 $`n_H`$ 最多算到 $`n_C`$ ，mean 和 variance 不变 |
| Prior（论文） | $`\alpha_0=\beta_0=1`$ （论文举的例子） | Normal-inverse-gamma 的参数论文没给数值 |
| 符号 | $`\bar x_{Hk}`$ 、 $`v_{Hk}`$ ：第 $`k`$ 个 covariate 在 external 的平均值和 variance； $`\bar x_{Ck}`$ 、 $`v_{Ck}`$ ：在 current 的； $`y`$ 、 $`n`$ ：events 和人数； $`\theta_C`$ ：current control 的 response rate | $`y_i`$ ：第 $`i`$ 个 current control 病人的 outcome； $`\theta_C`$ 、 $`\sigma^2`$ ：current control 的 mean 和 variance；covariates 的符号同左 |
| 几个 external study | 每个 study 各有自己的 $`D`$ 和 $`\pi`$ ，每个都可以借或不借； $`J`$ 个 study 共 $`2^J`$ 个 model，一起加权平均 | 同左 |
| 估计与推断 | $`\theta_C`$ 的 posterior 是各个 model 的 posterior 按 posterior 概率加权平均； $`\theta_T\sim\text{Beta}(\alpha_0+y_T,\ \beta_0+n_T-y_T)`$ ； $`P(\theta_T\gt \theta_C)`$ 超过门槛就算有效 | $`\theta_C`$ 的 posterior 同左；treatment arm 怎么算，论文没写 |
| Current 数据要求 | 每个 arm 的 n 和 events，加 covariates 的平均值和 SD 或比例；不一定要个体层数据 | Current control 的 n、mean、SD，加 covariates 的平均值和 SD 或比例；不一定要个体层数据。论文的 variance 除以 $`n`$ ，不是 $`n-1`$ |
| External 数据要求 | n 和 events，加汇总协变量的平均值和 SD 或比例 | n、mean、SD，加汇总协变量的平均值和 SD 或比例 |
| 协变量使用方式 | 只用来算 $`\pi`$ ，不调整 outcome 到共同目标人群 | 同左 |
| 什么时候不借 | 没有硬性的停止； $`D`$ 越大，或者 outcome 差得越多，借的概率一般越小 | 同左 |
| 报告结果与借用诊断量 | Risk difference、两个 arm 的 response rate、 $`P(\theta_T\gt \theta_C)`$ | Current control 的 mean |

Survival：论文没有。

### 4.25 Entropy balancing（binary、continuous，用汇总协变量）

Morikawa, Komukai & Hattori (2026) 的方法。论文里两个版本的缩写是 EB 和 EBW；这份文档里 EB 已经指 empirical Bayes，所以写全名。给 current 的病人加权，让他们的 covariates 平均值等于 external 的汇总协变量，再用 external 的 outcome 平均值改进 current 的估计。最后二选一：比较调整后的估计和只用 current 的估计，前者的 MSE 不更大就借，否则只用 current。Covariates 用来调整，所以属于C。它不单独报 调整后结局差异度，而是放在 MSE 里：调整后的估计和 current 的平均值差得多，MSE 就大，就不借。

| | Binary、continuous |
|---|---|
| 实现状态 | 候选、未实现 |
| 借用策略 | C，协变量调整后的结局自适应借用；只有借和不借两种结果 |
| 适用的数据情况（第 2 节） | 情况 ⑩ |
| 结局模型与借用机制 | 不写完整的 likelihood。<br>(1) 第一组权重 $`w_i^{(1)}`$ ：让 current 的 covariates 平均值等于 external 的， $`n^{-1}\sum_i w_i^{(1)}x_i=\bar x_H`$ 。<br>(2) 用 linear regression 从 covariates 预测 outcome，得到 $`\hat\eta_i`$ 。EB 版用普通 least squares；EBW 版用第一组权重做 weighted least squares，是 doubly robust 的。<br>(3) 第二组权重 $`w_i^{(2)}`$ ： $`n^{-1}\sum_i w_i^{(2)}w_i^{(1)}\hat\eta_i=\bar y_H`$ 。<br>(4) 调整后的估计 $`\hat\theta_P=n^{-1}\sum_i w_i^{(2)}y_i`$ 。两组权重各自的平均值都是 1。<br>假设：covariates 相同的病人，两边 outcome 的平均值相同；external 里有的病人类型，current 里也要有 |
| 关键参数 | 第一组权重用哪种 entropy 函数，程序从四种里自动选，选让第二组权重最均匀的那种；判断 bias 的门槛 $`c_n`$ ，论文用 $`\sqrt{\log n}`$ |
| Prior（论文） | 没有 prior（frequentist） |
| 符号 | $`x_i`$ 、 $`y_i`$ 、 $`n`$ ：current 的 covariates、outcome 和人数； $`\bar x_H`$ 、 $`\bar y_H`$ ：external 的平均值； $`\hat\theta_I=\bar y`$ ：只用 current 的估计； $`\hat V_P`$ 、 $`\hat V_D`$ ： $`\hat\theta_P`$ 和 $`\hat\theta_P-\hat\theta_I`$ 的 variance； $`[\cdot]_+`$ ：小于 0 时取 0 |
| 估计与推断 | $`\hat V_P`$ 、 $`\hat V_D`$ 用 bootstrap 算，每次用同一批重抽的病人算两个估计。调整后的 MSE $`=\hat V_P+\text{bias}^2`$ ； $`\lvert\hat\theta_P-\hat\theta_I\rvert\gt c_n\sqrt{\hat V_D}`$ 时 $`\text{bias}^2=[(\hat\theta_P-\hat\theta_I)^2-\hat V_D]_+`$ ，否则是 0。只用 current 的 MSE $`=s_y^2/n`$ 。前者不大于后者就报 $`\hat\theta_P`$ ，否则报 $`\hat\theta_I`$ |
| Current 数据要求 | 个体结局及个体协变量 |
| External 数据要求 | n、outcome 的平均值，加汇总协变量的平均值；决定借不借要用 bootstrap，还要知道这些汇总均值估计量（covariates 和 outcome）的联合 covariance matrix，一般的汇总协变量里没有；论文的实例用了 external 的可逐人关联的个体结局及个体协变量来算 |
| 协变量使用方式 | [calibration]，再加 linear regression |
| 什么时候不借 | MSE 比只用 current 大，就只用 current |
| 报告结果与借用诊断量 | 一组的平均值。用到 trial 时是估 current control，treatment effect 要另外和 treatment arm 相减 |

## 5. 第一版暂不纳入的方法和变体

| 方法 | 原因 |
|---|---|
| EXNEX（binary、continuous） | 作者的 RBesT 没有；OncoBayes2 用于 basket trial 和剂量探索 |
| Multisource exchangeability model（binary） | 是 basket trial 的方法，不是借 external control |
| MEM + BART（continuous） | External 只有 control 时不是论文的设定；借用权重随 seed 变 |
| EB power prior（binary、survival） | Binary 不做；survival 原文没有，是我们自己的推广，先放着 |
| EB-rMAP（survival） | 原文有 constant hazard 版，这次只接 binary、continuous |
| Calibrated power prior | 怎么做由 Jiayue 定；等她的 draft PR（issue 64） |
| PDCCPP power prior | 原文只有 normal、variance 已知、一个 study |
| Model averaging / stacking | 不做。仓库里有一份 binary 试跑：logistic regression 分别 fit 不借、两种固定权重、BHM、commensurate，再用 hdbayes 的 stacking 权重混合 treatment 系数的 posterior draws；没有 engine |
| SPx（binary） | A和C混合：直接借、用 covariates 回归预测、不借，三个 model 加权平均。回归要靠多个 external studies，第一版按一个 study |
| PW-MEM（binary、continuous） | C：先 PS weighting，再看加权后的 outcome 像不像（Wei et al. 2024）。第一版不做 |
| Case-weighted power prior（binary） | 论文和作者代码都没有 |
| srEC（binary） | 论文和 package 都没有 |
| PIP、PS-SAM、PSCL、PS power prior（survival） | 原文没有 survival 版；PSCL 作者的 survival 方法是 PS-stratified KM |
| PS commensurate（continuous） | 原文只有 binary |
| Psioda (2025) 的 PS 加权 power prior（beastt） | 和 Wang/Lu 的分层 PS power prior 是不同的方法，这一版不做 |
| LEAP（survival） | 没跑过 |
| Adjusted regression | 只当 benchmark 的参照，分析者选不到 |

## 6. 待完成的实现、数据接口和发布验证

| 方法或功能 | 差哪一步 |
|---|---|
| PIP（binary、continuous） | 在 PR 3，合并前要改：continuous 的 weak 部分、几个 study 用 MAP、 $`\psi`$ 网格 0.01 |
| Binary、continuous 混合粒度的结局数据（③、⑥、⑦、⑧） | 现有单表上传要求所有结局都按患者记录或都按 arm/study 汇总；目前可把有个体结局的一边汇总为 n、events 或 n、mean、SD 再上传。此为接口限制，仍需增加直接接受混合粒度的入口。 |
| Survival 外部汇总结局（③、⑥及不使用汇总协变量的⑩） | 部分引擎已实现；平台目前 survival 上传只收个体结局（time/event），需要增加共同时间切点、各段 event count 和 at-risk exposure 的输入与校验。 |
| Covariate-adjusted No borrowing（②、③、⑩及无 external 的情况） | 统计上只依赖 current 的可关联个体结局及个体协变量。Survival ③的引擎已有相应处理，等待上传入口；其他情况接口仍要求 external 协变量，需要解除这个不必要的约束。 |
| 使用汇总协变量的候选方法（⑩：BASIS、Entropy balancing、CARB） | 是否纳入第一版待决定。需增加方法引擎及汇总协变量入口，并按方法检查必要的联合协方差、SD、数据单位、study/arm 对应及校准可行性等；CARB 的双侧汇总数据组合另需支持。 |


**发布前的跨方法检查（新增文档要求，不代表已完成）：**
- 对同一模型、相同 prior 和相同 estimand，核对个体结局与对应汇总结局实现是否得到一致的推断；如使用不同模型或 prior，明确标注差异。
- 参照方法与借用方法应采用可比的目标人群、治疗效应尺度、分析时间点和方向；检查 covariate-adjusted No borrowing 与无借用端点是否一致。
- 检查数据结构、参数、适用性、计算诊断与结果解释是否通过真实的端到端测试。不能仅因引擎在 main 上即视为发布就绪。
- 明确每种借用诊断量的含义及单位，避免将 mixture 概率、ESS、ENE、打折人数直接比较。

## 7. 本版暂不支持的数据结构

- **External 只有汇总协变量，没有结局数据**：不能用该来源借用结局信息。
- **External survival 只有已发表的 median、hazard ratio 或未经处理的 Kaplan–Meier 曲线**：median 和 HR 不足以确定每个区间的事件数与风险暴露时间；HR 通常是两个组的相对效应而非单一 control arm 的结局数据。KM 曲线可在合适数据及假设下重建 survival time/event，但本平台尚未接入 KM 重建功能；原始与重建的个体结局应标注区分。

## 8. 这份文档不讨论的

- 发布方式、临床数据是否只在本地处理、用户怎么接自己的 language model：留到部署方案再定。第一版按 community tool 设计，以后别人可以加方法。
- 不同方法之间的系统性性能比较与 simulation/operating characteristics：另外讨论；比较时的 estimand、模型及诊断量定义见第 1 节。
- 安装：用 hdbayes、psborrow2 的方法要装 CmdStan，EXNEX 要装 JAGS；第一版的安装说明里写清。
