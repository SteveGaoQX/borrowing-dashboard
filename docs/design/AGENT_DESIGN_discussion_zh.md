# Agent 层设计（讨论稿）

> Historical discussion draft. The agent runtime was replaced on 2026-11-15 by Codex/Claude Code adapters and LangGraph. SDK/Gemini paths below describe the retired prototype; see README.md and ADR-001 for the current runtime.

2026-10-20 · Steve (Qiuxin Gao) · 供徐老师、Yao Zhao 讨论 · 草稿，未评审 · 对应 Yao 清单 task 5–6 与 `docs/TASKS.md` §7.9 ·
英文版：`docs/design/AGENT_DESIGN.md`

标记：**【已有】** 仓库中已实现（附路径）；**【新增】** 本稿提议、尚未实现；**[D]** deterministic gate；**[LLM]** 由 LLM 推理；**[人]** 人工确认。

## 0. 要点

1. **LLM 只产出三样东西**：结构化的 analysis plan（选方法、参数、理由），论文没有规定的超参数的调参方案，结果的文字解释。每一样都要先过一个 deterministic gate 才生效；所有数字只来自 R engine。
2. **一个方法 = 一个 skill + 每个已验证 endpoint 一个 tool。** Tool 是不含 LLM 的确定性函数（同输入、同 seed、同输出）；skill 是写给 agent 的一页说明书；skills index 由脚本从 CHECKLIST 和 register 生成。
3. **Task 5 验收分两层**：tool 层不经 LLM，用 saved run 的输入调用 tool，输出须在容差内等于 saved 结果；agent 层用自然语言描述同一个 run，agent 自己选方法和参数，数字仍须一致。
4. **顺序**：checklist → runs/ → tools → calling tests → flow。第一个 tool 是 RMAP：它是 CHECKLIST 中唯一既为 validated、又有 ready engine 的方法。
5. **可行性**：`rmap_binary` 已经做成 MCP tool 原型并跑通。通过 MCP handler 重放保存的 RMAP run，在同一台机器、同一组版本下结果逐位一致（§8，代码未提交）。

## 1. 徐老师的四个问题：提议的决定与理由

### Q1 哪些步骤 deterministic，哪些交给 LLM？

**决定：LLM 提议，gate 裁决。** LLM 只做三件事：把需求写成 plan，为论文没规定的超参数提出调参方案，解释结果。数据检查、候选方法集、参数校验、执行、比较指标、数字核对全部是 deterministic 的（逐步列表见 §4）。

**理由**：README 第一条硬约束是“UI 中没有任何数字由 LLM 产生”。LLM 的输出被限制为可校验的结构化对象（plan JSON、解释文本），每一种都有自动检查【已有：`agent/tools.py` 的 `validate_plan` / `submit_plan`，`agent/explain.py` 的 `render_explanation`】。这样 LLM 出错会被 gate 拦下，而不是被用户发现。在这个分工下，benchmark v0.2 得分 19/19，解释步骤的数字核对第一次提交即通过（核对了 49 个数字）【已有：TASKS 4.6b、4.9】。

**关于“超参数跟论文，论文没说的由 agent 调”**：agent 调参的含义是由 agent 选择 calibration 目标和 scenario（这部分是推理），具体数值由 design mode 的模拟计算（这部分是 deterministic）。**永远不能针对当前 trial 的结果调参**【已有：planning prompt 规则 7】。

### Q2 Design mode 与 analysis mode

**决定**：两种模式共用同一套 per-method tool，plan 增加一个 `mode` 字段【新增】。

- `analysis`【已有，即现有的全部流程】：internal 与 external 都是真实数据。输出估计值、区间、决策概率和 ESS。
- `design`【新增】：external（historical）固定为真实的观测计数，internal（current trial）按 scenario grid 模拟，grid 包括真实 p_c 偏离历史均值的 drift、n_c 和效应量。每个 replicate 调用同一个 tool，输出 operating characteristics：type I error、power、bias、RMSE、coverage，以及 ESS 和 borrowed fraction 的分布。在 design mode 中，agent 只负责提出 scenario grid 和 OC 准则，由用户确认。

**理由**：OC 是超参数的函数，所以 design mode 正是确定（并 prespecify）论文未规定的超参数的合适场所：先用 design 定参数，再做 analysis。两种模式调用同一个 validated tool，保证模拟和分析用的是同一份代码。

**现状与差距**：模拟框架已经存在【已有：`engines/exec/simulate.R`、`src/dynborrow/sim/scenarios.py`，Rockfish 上已跑完 40 scenarios × 1000 reps × 9 configurations 的 OC grid，dashboard 有 Simulations 页】。但 `simulate.R` 每个 replicate 都按 `p` 重新抽取 historical 计数（第 36 行），也就是连 external 也一起模拟了。Design mode 需要增加一个“historical 固定为观测计数”的选项【新增】。

### Q3 binary / continuous / survival 怎样 routing

**决定**：routing 完全 deterministic，由数据的 `endpoint.type` 决定，LLM 不做猜测。

- Tool 按 (method, endpoint) 建立，只为 CHECKLIST `validation_by_endpoint` 中标为 validated 的组合建 tool，例如 `rmap_binary`。
- 某个组合没有 tool 时，请求自动进入 `unsupported_requests`，理由取自 CHECKLIST 的 `endpoint_gaps`。
- 每个 endpoint 固定一组 estimand：binary 是 p_control 和 risk difference【已有】；continuous 是 control mean 和 mean difference【新增】；survival 须先确定用哪一个 log HR【新增，待定】，因为 MDS-1 的教训是同一份数据可以有三种不同的“log HR” truth（conditional、unadjusted Cox limit、unadjusted exponential limit）。

**理由**：不同 endpoint 的 likelihood、estimand 和 ESS 定义都不同，而且 validation 本来就是按 endpoint 记录的。这样，“不支持”就变成“没有这个 tool”这一确定性结果，不依赖 LLM 判断。

**现状**：`dataset.schema.json` 的 `endpoint.type` 目前只允许 `binary`，register 中 10 个 ready engine 也全是 binary【已有】。continuous 和 survival 需要补 dataset schema 和 engine adapter【新增】。

### Q4 没有 gold standard 时怎样比较方法（每个方法都输出 ESS）

**决定**：不问“哪个方法对”，只问“借了多少、代价是什么”，分三层：

1. **共同指标**【已有，10/19 完成：`engines/R/21_comparison_metrics.R`、`src/dynborrow/compare.py`】：凡是有 Beta-mixture effective prior 的 engine（目前除 COMMENSURATE 和 PSCL 外的所有 ready 方法）都输出同一个 comparison block，包括 effective control prior 的 ELIR ESS、borrowed ESS、borrowed fraction（ESS 尺度，0 = 不借，1 = full pooling）和 Box prior-predictive tail p-value。在 run 层再计算 anchor positions，即每个方法落在 NO_BORROW 与 FULL_POOL 之间的位置。
2. **通用 ESS 兜底**【新增】：用于没有 Beta-mixture effective prior 的方法，即 COMMENSURATE、PSCL 以及以后的 continuous / survival 方法。定义为 posterior-precision ESS = p̂(1−p̂)/Var(p_c | data) 减去 NO_BORROW 的同一量（continuous 用 σ²/Var(μ_c | data)），含义是“相当于多了多少个 control 病人”。
   - 适用范围：任何能给出 control 参数后验方差或 SE 的方法都能计算。
   - 标注方式：它是 data-dependent 的 posterior 量，单独标注定义，不与 ELIR prior ESS 放在同一列。
   - 冲突时它可以为负，表示精度比不借还差。
   - 与已有指标的关系：`compare.py` 中的 `precision_fraction` 是同一思路的 0–1 版本。
3. **同等 borrowing 下比较**【新增】：在 design mode 中，先把每个方法的主超参数 calibrate 到同一个 ESS（或同一个 type I error 上限），再比较 power、bias 和 RMSE。

**理由**：power 和 type I error 只是超参数的函数（徐老师语），在默认超参数下比较没有意义。ESS 是唯一能跨方法对齐的量，matched-ESS 比较回答的是“同样借这么多，哪个方法更稳”。

## 2. “每个方法一个 MCP tool” 的含义

**定义**：一个 method tool 由三部分组成：一个确定性的 Python 函数、一个 JSON input schema、一个固定的 output schema（`result.schema.json`）。

- 输入：dataset（或 `dataset_ref` 加 hash）、`params`、estimand、execution（seed、n_draws、credible_level）和 decision rules。其中 `params` 原样取自 register 中该方法的 `params_schema`，estimand、execution 和 decision rules 与 `plan.schema.json` 相同。
- 内部：走现有 runner 的单配置路径。
- 输出：标准 result，包括 comparison block 和 provenance。

Tool 中没有 LLM，同输入、同 seed 必然给出同样的输出，所以可以用 saved run 做回归测试。

**MCP 只是传输层。** 同一个函数有三种接入方式：
1. 通过 in-process MCP server 提供给 Claude backend。现有 5 个 planning tool 就是这样接入的【已有：`agent/backends/claude_sdk.py`，`create_sdk_mcp_server`，tool 名为 `mcp__dynborrow__*`】。
2. 作为 function declaration 提供给 Gemini【已有：`agent/backends/gemini.py`】。
3. 通过 stdio MCP server 提供给外部 client，例如 Claude Code、Codex 或 Yao 的 agent【新增；`.venv` 中已有 `mcp` 2.3】。

**Agent 怎样“调用” tool**：在 dashboard 中，agent 选 tool 的方式是在 plan 里写 `method_id` 和 `params`，执行永远经过 confirmed plan 和 runner【已有：`engine/runner.py` 的 `gate_plan`、`run_plan`】，再由 runner 对每个 configuration 调用相应的 method tool【新增】。测试 harness 用自动确认代替人工确认，其余步骤完全相同，因此 agent 层测试测的就是真实路径。Tool 自身的 gate（schema、status = ready、数据检查、hash、provenance）对任何调用方式都生效。

### Worked example：RMAP（binary）

| 项 | 内容 |
|---|---|
| Tool 名 | `rmap_binary`【新增；原型已实现，见 §8】。执行类 tool 放在单独的 MCP server `dynborrow_methods` 中，与只读的 planning tool 分开授权，所以 Claude 看到的名字是 `mcp__dynborrow_methods__rmap_binary` |
| 输入 | `dataset`：binary，≥ 1 个 historical control study，建议 ≥ 3 个。<br>`params`：原样取自 register RMAP 的 `params_schema`：`tau_prior` {HalfNormal, scale > 0, 默认 0.5}、`robust_weight` ∈ [0, 1]（默认 0.2）、`robust_mean` = 0.5（vague 分量的中心 m，按 RBesT 规则得 Beta(2m, 2(1−m))；二分类固定为 0.5，即 Beta(1, 1)）、`beta_prior_sd` > 0（默认 2，MAP 截距 μ 的先验 SD）、`n_components` 1–4（默认 3，AIC 选择的上限）、`mcmc` {4 chains, 6000 iter, 2000 warmup}，`additionalProperties: false`。<br>另有 `estimand`（treatment prior 与 control vague prior，默认 Beta(1,1)）、`execution`（默认 seed 20261020、20000 draws、0.95）和 `decision_rules`。完整 JSON 见附录 A。 |
| 调用链 | 1. `MethodRegister.validate_params("RMAP", …)` 补默认值并校验【已有】。<br>2. `check_dataset` 和 `compatibility`【已有】。<br>3. 生成 envelope（含 data_hash、config_hash）【已有：`runner._envelope`】。<br>4. `Rscript engines/exec/run.R` → `run_configuration` → `engine_rmap_rbest`，依次调用：`RBesT::gMAP`（logit 随机效应 meta-analysis）→ `automixfit`（用 Beta mixture 近似 MAP，按 AIC 选不超过 n_components 个分量）→ `robustify`（按 RBesT 规则加入 vague 分量 Beta(2m, 2(1−m))，m = robust_mean，权重为 robust_weight）→ `postmix`（用当前 control 数据更新）→ `comparison_block`。<br>5. 按 `result.schema.json` 校验【已有】。 |
| 输出 | `estimates`：p_control 为 mixture_exact，risk_difference 为 seeded Monte Carlo，均含 mean、median、sd 和区间。<br>`decision_probabilities`。<br>`borrowing.weight`：值为 1 − robust_weight，定义为 `rmap_prespecified_informative_weight`。<br>`borrowing.prior_ess`：elir、moment、morita 三个值，不平均。<br>`conflict_diagnostics`：posterior informative weight、tau 后验、max R-hat、MAP 自身的 ESS。<br>`control_prior_mixture`。<br>**`borrowing.comparison`**：prior_ess_elir、borrowed_ess、borrowed_fraction，以及 prior_predictive 的三个 tail。<br>`warnings`：H < 3 或 R-hat > 1.05 时给出。<br>`provenance`：hash、seed、R 与包版本、runtime。<br>标准 result 原样放在 `result` 字段中，因为 `result.schema.json` 的根设了 `additionalProperties: false`，不能直接加字段。Tool 在外层另加三项【新增】：`params_resolved`；`param_sources`，记录每个参数来自调用方还是 register 默认值，plan 层再细分为用户、论文默认值和 agent 调参；`dataset_warnings`。 |
| 真实数字 | 来自 `examples/runs/rbest_as_placebo/rmap.result.json`【已有】，使用 register 默认参数。数据是 RBesT 强直性脊柱炎 placebo 数据：8 个历史研究，共 513 个 control；当前 control 1/6，treatment 14/24。<br>结果：prior ELIR ESS 27.9，borrowed fraction 0.054，prior-predictive two-sided 0.96，posterior informative weight 0.904，P(RD > 0) = 0.993。Engine 在 Mac 上的运行时间为 3.2 s。 |

**写这个例子时发现 register 与 engine 有三处不一致**，说明每个 tool 都需要一个 schema–engine parity 测试：
1. `robust_mean` 在 `params_schema` 中（默认 0.5），但 `engine_rmap_rbest` 不读取它。vague 分量取自 `estimand.control_vague_prior`，其默认值 Beta(1,1) 的均值恰好是 0.5。如果传入 `robust_mean = 0.3`，会被接受，然后被静默忽略。
2. engine 读取 `beta_prior_sd`（MAP 截距 μ 的先验 SD，默认 2），但它不在 `params_schema` 中，而 schema 设了 `additionalProperties: false`，所以无法通过 register 设置这个参数。
3. `n_components` 实际上是 AIC 选择的上限（`Nc = 1..n`），而不是固定的分量数。

**2026-10-25 已按 Steve 的决定修改**（RMAP 1.0 → 1.1）：
1. engine 按 RBesT 规则读取 `robust_mean`：vague 分量直接由 `RBesT::robustify` 生成，即 Beta(2m, 2(1−m))，不再跟随 `estimand.control_vague_prior`。但 m ≠ 0.5 时这个 Beta 必有一个参数 < 1，RBesT 拒绝计算这种先验的 ELIR ESS，而每个结果都要报 ELIR ESS。所以 Steve 当天决定：二分类的 `robust_mean` 固定为 0.5，登记表只接受 0.5，engine 也在跑 MCMC 之前拒绝其他值，作为第二道防线；做连续终点时再放开。
2. `beta_prior_sd` 加入 RMAP 和 SAM（informative_prior = map 时）的 `params_schema`：默认 2，必须 > 0。
3. `n_components` 名字不变，说明改为“最多几个分量，按 AIC 选”，agent 提示词同步（planning-v0.3）。

存档的计划全部使用 `robust_mean = 0.5` 和 control vague prior Beta(1,1)，所以已有结果不变。RMAP 的 schema–engine parity 测试在 `tests/test_register_engine_parity.py`；同一个文件列出了 SAM 仍然设不了的 engine 参数。

## 3. Skill 与 skills index

**Skill**【新增】是每个方法一页、写给 agent 看的说明书，由该方法的 METADATA.md、HYPERPARAMS.md 和 register 条目压缩而成。格式是带 front matter 的 SKILL.md：Claude Code 可以直接把它当作 skill 加载；对 Gemini，则由一个 `get_skill(method_id)` tool 返回，这个 tool 是现有 `get_method_doc` 的扩展。每个 skill 有以下固定小节：

- **何时用、何时不用**：来自 METADATA 的 use cases 与 edge cases。以 RMAP 为例：适用于 ≥ 3 个历史研究、summary-level 数据；H = 1–2 时 τ 基本由先验决定；当前试验样本小时无法探测冲突。
- **数据要求与 endpoint → tool 映射**：只列出 validated 的组合。
- **超参数表**，列为：参数 | 论文怎么说（附页码）| register 默认值 | agent 可否调 | 怎么调。
  - 规则：论文给了值就用论文的值；论文没给的才标 `agent_may_tune`，而且只能通过 design-mode calibration 或 sensitivity grid 来确定，不能针对当前结果调。
  - RMAP 示例：`tau_prior` 可调（sensitivity grid {0.25, 0.5, 1}，H < 3 时必须报告）；`robust_weight` 可调（按 design mode 的 type I 上限 calibrate）；vague 分量和 `n_components` 不可调；`mcmc` 只能调大。
  - 现有 HYPERPARAMS.md 草稿还没有“论文怎么说”这一列，需要在 round 2 评审时补上。
- **如何读输出**：例如，哪个 weight 是 prespecified、哪个是 posterior；三个 ESS 不能平均。
- **Validated runs**：指向该方法的 `runs/<k>/`。

**参数来源的记录**【新增】：plan 中每个参数都带一个 `source`，取值为 `analyst`、`paper_default`、`register_default` 或 `agent_tuned`。`agent_tuned` 的参数必须附 tuning record（准则、scenario grid、OC 结果的 run_id），并在 plan preview 中作为阻塞性的 review question 显示，人工确认后才能执行。

**Skills index**【新增】是一个由脚本生成的文件，例如由 `scripts/build_skills_index.py` 生成 `skills/INDEX.yaml`（与现有的 `scripts/build_checklist.py` 同一思路）。每个方法一条，包括：
- method_id 和 review row；
- 别名，例如 “rMAP”“robust MAP”“MAP prior”，也包括中文名；
- endpoint → tool 名；
- 每个 endpoint 的 validation 状态和 runs；
- skill 路径、register status、是否已评审。

Index 的来源只能是 CHECKLIST.csv、methods.yaml 和 skills/，禁止手改。Agent 的 system prompt 中只放 index 的简表，需要时再调用 `get_skill` 读取全文。

## 4. 从 query 到解释的完整流程（task 6）

| # | 步骤 | 谁 | 现状 |
|---|---|---|---|
| 1 | 读数据：schema 与语义检查，计算 data hash | [D] | 已有 `describe_dataset` |
| 2 | Routing：endpoint 取自数据，mode 取自请求（不明确时提问） | [D]，mode 不明确时由 [LLM] 提问 | endpoint 已有（仅 binary）；mode 为新增 |
| 3 | 候选集：按 endpoint × status × 数据要求过滤 index | [D] | 已有 `list_methods`；改为读取 index 是新增 |
| 4 | 读 skill，选择方法和角色（含 NO_BORROW / FULL_POOL anchors），设定参数并写明理由；design mode 下还要提出 scenario grid | [LLM] | 已有 `get_method_doc`；skill 为新增 |
| 5 | Plan 校验：schema、参数、兼容性、anchors、hash，以及参数来源与 tuning record 检查 | [D] | 已有 `validate_plan` / `submit_plan`；来源检查为新增 |
| 6 | Plan preview 与确认；agent 调过的参数在确认前一直阻塞执行 | [人] | dashboard 已有；阻塞规则为新增 |
| 7 | 执行：每个 configuration 调用对应的 method tool；design mode 由 simulation harness 反复调用同一个 tool | [D] | 已有 `run_plan` → `run_one`；tool 封装与 design harness 为新增 |
| 8 | Correspondence：检查实际执行的调用是否等于确认的 plan | [D] | 已有 `PlanningSession.correspondence()` |
| 9 | 比较：comparison block 与 anchor positions，加上 posterior-precision ESS | [D] | 前两项已有；ESS 为新增 |
| 10 | 解释：agent 读取结果和 skill，写出解释 | [LLM] | 已有 `ExplanationToolbox` |
| 11 | 数字由程序填入：agent 只写引用，程序填数字，权重和有效样本量带定义；结果里没有的数由 `calculate` 计算并带算式；手打的数字会被退回（2026-11-14 起；此前是核对每个手打的数字是否出现在结果中） | [D] | 已有 `render_explanation`、`calculate` |
| 12 | Provenance：plan、record、hash 和版本落盘 | [D] | 已有 run record |

整个流程中只有第 4 和第 10 步（以及第 2 步的追问）由 LLM 推理，第 6 步由人确认，其余都是 deterministic gate。

## 5. Task 5 验收：两层

**Tool 层**【新增】不经 LLM，纳入 CI。

- 做法：对每个 `codebase/methods/<row>/runs/<k>/`（包含 input.json、params.json、seed、expected.json），直接调用对应的 tool，把输出与 expected.json 逐字段比较。
- 容差按数值来源分级，并写在每个 run 的 CHECK.md 中：
  - closed form：≤ 1e-8；
  - quadrature：≤ 1e-6；
  - Monte Carlo / MCMC：同 seed、同版本时应完全复现；跨机器或跨版本时，用 ≤ 3 × MCSE 或预先写定的容差（例如 RBesT vignette 测试中的 τ 均值 ±0.04、ELIR ESS ±3）。
- 附加检查：`params_resolved` 等于 params.json（没有静默默认值）；schema–engine parity；provenance 中的包版本等于 renv.lock 锁定的版本。
- 缺口：provenance 目前不记录 platform（`R.version$platform`），所以无法自动判断两次运行是否属于“同一 build”。建议补上。

**Agent 层**【新增】让 LLM 在环中执行同一批 runs。

- 做法：为每个 run 人工写一句自然语言描述，放在 agent 检索不到的位置，处理方式与 benchmark 答案相同。
- 示例（RMAP 的 RBesT vignette run，已有对应的 testthat 测试）：“用 8 个历史 placebo 研究建立 robust MAP prior，τ 用 half-normal(1)，vague 分量权重 20%；当前试验 placebo 1/6、treatment 14/24，treatment prior Beta(0.5, 1)；报告 P(RD > 0)；seed 34563，100000 draws。”
- 要求：agent 必须自己选对 tool，把统计超参数设对（补默认值后与 params.json 一致）。数值设置（`mcmc`、`n_components`）不要求一致，但数字必须在 tool 层的同一容差内；执行后的数字与 expected 一致，解释通过数字核对。
- 评分：方法准确率、参数准确率、数值一致率、解释核对通过率。
- 变体：换一种说法；改用中文；故意少给一个参数，此时 agent 应当提问，或使用论文默认值并加以标注，而不是猜测。
- 打分器沿用现有的 benchmark scorer【已有：`benchmark/`、`scripts/run_benchmark.py`】。

## 6. 依赖关系与顺序

依赖链为：checklist（task 1–3）→ runs/（task 4）→ tools（task 5a）→ calling tests（task 5b）→ flow（task 6）。

现状：
- Round 1 已完成：24 个方法文件夹，METADATA 和 HYPERPARAMS 都还是 draft。
- **各方法的 `runs/` 目前只有一个 README（拟定的 run 列表），还没有任何保存好的 run 文件夹**；这属于 round 2，尚未开始。
- Register 中有 10 个 ready 的 binary engine。

因此，在 round 2 交付 runs/ 之前，tool 层测试先用已有材料作过渡输入：engine 参考测试（如 `engines/tests/testthat/test-reference-runs.R`）以及 `examples/runs/` 中的 envelope + result 对。

CHECKLIST 中 `simulation_validation_status = validated` 的行有四个：

| 行 | 方法 | validated 的 endpoint | 是否有 platform engine | 结论 |
|---|---|---|---|---|
| A5 | RMAP | binary（check + package），continuous（package） | 有（binary，ready） | **第一个 tool**：`rmap_binary` |
| A3b | PDCCPP | continuous（in-house，对照论文表格） | 无 | 等 continuous schema 和 adapter |
| B3 | PS-KM | survival（psrwe） | 无 | 等 survival schema 和 adapter |
| B9 | Tan two-step | survival（in-house） | 无 | 同上 |

如果按 endpoint 适用同一规则（该 endpoint 为 validated，且 engine 为 ready），binary 的第一批还可以加入 PP_FIXED、NPP、SAM、DISCOUNT_PRIOR、TEST_THEN_POOL 和两个 anchors（NO_BORROW、FULL_POOL）。COMMENSURATE（需要 Rockfish / Stan）和 PSCL（需要 participant-level 数据）随后加入。A3a、B1、B4 的 binary endpoint 也是 validated，但它们在 register 中还不是 ready（没有 platform engine）。

## 7. 待讨论的问题

1. **MCP 还是普通 function tool？** Steve 2026-10-27 已定：用 MCP。每个方法的工具都做成 MCP tool（in-process server 已有；Gemini 继续用从同一批函数生成的 function declaration）。
2. **Agent 能否直接调用 method tool？** Steve 2026-11-17 改定（取代 10-27 的“可以”）：不能。agent 只做规划，分析师在 dashboard 上确认方案之前什么都不会执行（LangGraph 的确认步骤，和方案指纹绑定）；MCP 执行服务器也要由宿主程序绑定一份确认过的方案（`python -m dynborrow.mcp.server --approved-plan …`）。用户没给的参数照旧用方法登记表里的默认值，方案里标明哪些是默认值（`param_sources`，`register_default`）。
3. **谁维护 skills？** 提议：方法负责人（Lang Lang、Sijia）维护 METADATA 和 HYPERPARAMS，包括新增的“论文怎么说”一列；Steve 写 SKILL.md 正文并维护生成脚本；METADATA 标为 reviewed 之后，该方法才进入 index。最终评审由谁做？
4. **Agent 调过的超参数怎样记录和评审？** 提议见 §3（`source` 标签、tuning record、阻塞性 review question）。哪些 calibration 准则可以接受（type I 上限、ESS 上限、matched ESS）？由谁签字？
5. **通用 ESS 的定义**：posterior-precision ESS 能否作为“每个方法都输出 ESS”的统一兜底？还是对 COMMENSURATE 另做一次不含当前 control 的拟合，以得到 prior ESS？
6. **Task 5 的容差**：§5 按数值来源分级的方案是否足够？MCMC 方法是要求同 seed、同版本下精确复现，还是 MCSE 级别即可？
7. **范围与时间**：design mode 和 continuous endpoint 是否进入课程 demo，还是放到之后？multi-agent（徐老师主导）打算接在哪些 gate 上？

## 8. 可行性原型（2026-10-20，未提交）

为了确认 §2 的设计能落地，做了一个最小原型，只暴露一个 tool。

- `src/dynborrow/mcp/method_tools.py`：提供 `MethodTool` 和 `build_method_tool(method_id, endpoint)`。
  - Input schema 由三部分拼成：register 的 `params_schema`、`dataset.schema.json`，以及 `plan.schema.json` 的 estimand / execution / decision_rules。Schema 是自包含的（`$defs` 内联），MCP client 可以直接用它校验。
  - 调用前依次过四个 gate：input schema → dataset 检查 → compatibility（status、endpoint、历史研究数）→ params。
  - 执行走 `runner._envelope` + `runner.run_one`，与 confirmed plan 中的一个 configuration 走的是同一条路径。
- `src/dynborrow/mcp/sdk_server.py`：把同一个函数作为 in-process MCP server（`create_sdk_mcp_server`，server 名 `dynborrow_methods`）提供给 Claude。
- `tests/test_mcp_method_tool.py`：三个 tool 层测试（第 3 个为 2026-10-25 新增）。
  1. 非法输入（`robust_weight = 1.5`）和没有历史研究的数据在调用 R 之前就被拒绝，并说明是哪个 gate 拒绝的；不传 params 时，`param_sources` 全为 `register_default`。
  2. 通过 MCP handler 重放 `examples/runs/rbest_as_placebo/rmap.*`，并与保存的输出比较。由构造决定的字段（prespecified weight、robust 分量、ESS 尺度的两端、观测计数）必须完全一致；MCMC 派生的字段使用 Monte Carlo 量级的容差。

  3. `beta_prior_sd = 0.5` 经 MCP handler 传到 engine，MAP 均值比默认 SD 2 时更靠近 0.5；control vague prior 改成 Beta(2, 2) 时 robust 分量仍是 Beta(1, 1)；`robust_mean = 0.3` 在 input schema 这一关就被拒绝，不会调用 R；engine 自己的检查由 R 测试覆盖，报错写明 Beta(0.6, 1.4) 和 ELIR。

  三个测试都通过。
- **结果**：在这台 Mac 上（同 seed、同 R 与包版本），重放结果与保存的 RMAP 结果逐位一致，包括 MCMC 派生的量。
- **尚未做**：stdio MCP server、`dataset_ref`、agent 层测试；schema–engine parity 测试目前只覆盖 RMAP（2026-10-25）。

## 附录 A：`rmap_binary` 的输入 schema 与输出骨架

输入 schema【新增】。`params` 一段逐字取自 `src/dynborrow/register/methods.yaml`（register 0.1.0）。`estimand`、`execution` 和 `decision_rules` 为了易读写成指向 `plan.schema.json` 同名定义的引用；在原型中，这些引用和 `dataset.schema.json` 都被内联展开。`dataset_ref` 还没有实现。

```json
{
  "name": "rmap_binary",
  "description": "Robust meta-analytic-predictive (MAP) prior for the control response rate of a two-arm binary trial (RBesT gMAP -> automixfit -> mixcombine with a vague Beta component -> postmix). Deterministic given execution.seed. Returns the standard result object, including ESS (elir, moment, morita) and the cross-method comparison block.",
  "input_schema": {
    "type": "object",
    "additionalProperties": false,
    "required": ["dataset"],
    "properties": {
      "dataset": {
        "description": "inline dataset (dataset.schema.json; endpoint.type = binary; >= 1 historical control study, >= 3 recommended) or a reference to a dataset the server holds",
        "oneOf": [
          {"$ref": "dataset.schema.json"},
          {"type": "object", "additionalProperties": false, "required": ["dataset_id", "data_hash"],
           "properties": {"dataset_id": {"type": "string"}, "data_hash": {"type": "string", "pattern": "^sha256:"}}}
        ]
      },
      "params": {
        "type": "object",
        "additionalProperties": false,
        "properties": {
          "tau_prior": {"type": "object", "properties": {"dist": {"enum": ["HalfNormal"]}, "scale": {"type": "number", "exclusiveMinimum": 0}},
                        "default": {"dist": "HalfNormal", "scale": 0.5}},
          "robust_weight": {"type": "number", "minimum": 0, "maximum": 1, "default": 0.2, "description": "weight of the vague component; 0 = plain MAP"},
          "robust_mean": {"type": "number", "const": 0.5, "default": 0.5, "description": "centre m of the vague (robust) component, built by RBesT robustify(): Beta(2m, 2(1-m)). Fixed at 0.5 for the binary endpoint, which gives the uniform Beta(1, 1): every other centre gives a Beta parameter below 1, where the ELIR ESS that every result reports is undefined (Steve, 2026-10-25; to be reopened with a continuous endpoint). Unused when robust_weight = 0"},
          "beta_prior_sd": {"type": "number", "exclusiveMinimum": 0, "default": 2, "description": "SD of the normal prior N(0, sd^2) on the MAP intercept mu, the mean control rate on the logit scale (RBesT gMAP beta.prior); 2 is the RBesT default for binary data, about one patient's information at p = 0.5; matters with few historical studies or rare events"},
          "n_components": {"type": "integer", "minimum": 1, "maximum": 4, "default": 3, "description": "maximum number of Beta components in the mixture approximation of the MAP prior: RBesT automixfit fits 1..n_components components and keeps the lowest AIC (penalty k = 6, favours fewer components); the number used is reported as conflict_diagnostics.n_mixture_components_map"},
          "mcmc": {"type": "object", "properties": {"chains": {"type": "integer", "default": 4}, "iter": {"type": "integer", "default": 6000},
                                                    "warmup": {"type": "integer", "default": 2000}}}
        }
      },
      "estimand": {"$ref": "plan.schema.json#/properties/estimand", "default": {"quantities": ["p_control", "p_treatment", "risk_difference"],
                   "treatment_prior": {"dist": "beta", "a": 1, "b": 1}, "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}}},
      "execution": {"$ref": "plan.schema.json#/properties/execution", "default": {"seed": 20261020, "n_draws": 20000, "credible_level": 0.95}},
      "decision_rules": {"$ref": "plan.schema.json#/properties/decision_rules", "default": []}
    }
  }
}
```

输出骨架如下。外层的 `tool`、`params_resolved`、`param_sources`、`dataset_warnings` 和 `run_dir` 为【新增】，与原型的实际输出一致；`result` 内的字段均来自 `result.schema.json`【已有】。数值取自 `examples/runs/rbest_as_placebo/rmap.result.json`，已四舍五入；这里假设调用时没有传 params，所以全部取 register 默认值。

```json
{
  "tool": {"name": "rmap_binary", "version": "0.1", "method_id": "RMAP", "method_version": "1.1", "endpoint": "binary", "register_version": "0.1.0"},
  "params_resolved": {"tau_prior": {"dist": "HalfNormal", "scale": 0.5}, "robust_weight": 0.2, "robust_mean": 0.5, "beta_prior_sd": 2, "n_components": 3},
  "param_sources": {"tau_prior": "register_default", "robust_weight": "register_default", "robust_mean": "register_default", "beta_prior_sd": "register_default", "n_components": "register_default"},
  "dataset_warnings": ["no participant-level data: covariate-aware routes (PSCL) unavailable"],
  "run_dir": "runs/<run_id>",
  "result": {
    "schema_version": "0.1", "config_id": "rmap_binary", "status": "ok", "method_id": "RMAP", "method_version": "1.1",
    "engine": {"name": "RBesT", "package": "RBesT", "package_version": "1.12.0", "function": "gMAP/automixfit/mixcombine/postmix"},
    "estimates": {
      "p_control": {"mean": 0.2423, "median": 0.2373, "sd": 0.0761, "interval": {"type": "equal_tailed_credible", "level": 0.95, "lower": 0.1002, "upper": 0.4188}, "basis": "mixture_exact"},
      "p_treatment": {"...": "..."},
      "risk_difference": {"mean": 0.3335, "sd": 0.1224, "interval": {"lower": 0.0778, "upper": 0.5604}, "basis": "monte_carlo"}
    },
    "decision_probabilities": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0, "posterior_probability": 0.99285}],
    "borrowing": {
      "weight": {"value": 0.8, "definition": "rmap_prespecified_informative_weight"},
      "prior_ess": [{"value": 27.86, "definition": "elir"}, {"value": 5.83, "definition": "moment"}, {"value": 54.38, "definition": "morita"}],
      "conflict_diagnostics": {"posterior_informative_weight": 0.9037, "tau_posterior": {"median": 0.319}, "n_mixture_components_map": 2, "max_rhat": 1.0002},
      "control_prior_mixture": [{"weight": "...", "a": "...", "b": "...", "component": "map_1"}, {"component": "map_2"}, {"weight": 0.2, "a": 1, "b": 1, "component": "robust"}],
      "comparison": {
        "prior_ess_elir": 27.86, "vague_prior_ess_elir": 0, "full_pooling_ess_elir": 515.0,
        "borrowed_ess": 27.86, "borrowed_fraction": 0.054,
        "prior_predictive": {"x_control": 1, "n_control": 6, "expected_x": 1.83, "p_lower": 0.481, "p_upper": 0.815, "p_two_sided": 0.963}
      }
    },
    "warnings": [],
    "provenance": {"data_hash": "sha256:…", "config_hash": "sha256:…", "seed": 20261020, "n_draws": 20000, "r_version": "R version 4.5.1 (2025-06-13)", "runtime_s": 3.2, "executed_on": "local"}
  }
}
```
