# 改写清单时记下的疑点（2026-10-20）

2026-10-20 按 Steve 的要求把清单的说明改写成中文、缺口和待办按终点拆开。改写由 5 个 agent 分头完成，每一行都记下了它们拿不准的地方。
能用仓库里的文件或当天的检查查实的，已经直接改掉（每行的“已处理”）；其余的在表格对应格子里标着“待确认”，需要 Steve 或第二轮的同学判断。
这份清单只是工作记录，表格本身以 methods/<行号>/status.json 为准。

## A1
- 原待办“T2 C1-C4 closed-form configurations and C8 ...”同时涉及 binary（C1 和 C8 的 logit 部分）、continuous（C4）、survival（C3，无删失指数）和 count（C2 和 C8 的 Poisson 部分）。我按规则放在 binary 下并在句中注明其他终点，是否要拆开请确认。
- survival 有缺口（没有平台引擎），但 status.json 里没有任何 survival 待办，所以 survival 待办列表是空的。
- README.md 的 TODO 里还有一条没有进 status.json：把 PowerPriorEAP_Polak 在 codebase/packages/INDEX.csv 里改归 B1（或 park）。这里没有收录。
- 原待办写 formalize runs/1-4，但 runs/README.md 列了 5 项（第 5 项是 T3-7），第 5 项是否也要做成文件夹待确认。
- ROUND1_FINDINGS.md 提到 MacBook 上 WAIC-gated 论文文件夹“reference calibrated power”里有 Hupf et al. 2021 的模拟代码（其中有 JAGS 写的固定 power prior，alpha 0.1），从未运行、也没复制进仓库。status.json 的 own_project_use 没有列它，是否要列待确认。

## A2
- 原待办“decide and document the multi-study estimand”是方法层面的决定，但目前只牵涉 binary 引擎和 Bernoulli 的多研究函数，我放在 binary 下，请确认。
- npowerPrioR 依赖 rstan，每次使用都要现场编译 Stan 模型，并不需要 CmdStan 本身。我写成“可以在 Rockfish 或任何装了 CmdStan、能编译 Stan 模型的电脑上跑”，措辞请确认。
- survival 有缺口（没有平台引擎），但 status.json 里没有任何 survival 待办，所以 survival 待办列表是空的。
- ROUND1_FINDINGS.md 提到 MacBook 上 WAIC-gated 论文文件夹“reference calibrated power”里有 Hupf et al. 2021 的模拟代码，其中有一个正确归一化的 binary NPP（a0 ~ Beta(1,1)，Metropolis），从未运行、也没复制进仓库。status.json 的 own_project_use 没有列它，是否要列待确认。

## A3a
- **已处理：** 治愈率部分改成写准确差值（Separate 0.00083165、Combined 0、Pooled 0.00145863）。
- 冒烟摘要写 2019 Table 1 治愈率部分“reproduced to 0.001”，但 smoke_result.json 里 Pooled 与论文 0.25 的差是 0.00145863（README.md 的说法是“两位小数一致”），我在 confirm_summary 里标了待确认。
- 原待办要把 2019 Table 1 的复现存成 runs/1/，但 runs/README.md 的编号里 2019 Table 1 是第 2 项、第 1 项是 2017 第 3 节算例，编号待确认。
- continuous 有缺口，但 status.json 没有 continuous 待办。唯一相关的是 runs/README.md 第 5 项（normal.PP.EB 对闭式解），我在 general 的“formalize runs”那条里提到了它。
- README.md 仍写着期刊版 Table 1 未核对，并保留“Check the published Biometrical Journal version”这条 TODO，而 status.json 的 notes 和 ROUND1_FINDINGS.md 都说已于 2026-10-19 核对解决，README.md 已过时（不在本次输出范围内）。
- survival 和 count 原记录写 research extension，我在缺口里注明为可选，没有放进待办。

## A3b
- **已处理：** 作者补充材料确认已于 2026-10-19 取回（code/journal_supplement/，提交 d62f3c0），README 里“没取回”的旧说法已改；validated、None formal、unvalidated 三种说法的含义已在格子里解释。
- continuous 缺口的原文写 supplement not retrieved，但 codebase_links、chosen_reason 和 todos 都写明 2026-10-19 已取回（README.md 和 runs/README.md 也有几处仍写未取回）。我按“已取回、还没对比”来写，并标了待确认。
- simulation_validation_status 是 validated，而 chosen 写 (unvalidated)、validation_evidence 开头写 None formal。我按 codebase/README.md 的规则（c）和 README.md 的“unvalidated in the register sense”来解释，这样的表述是否可以请确认。
- 补充材料的 README_supplementary_data_S1.txt 说 find.S 只针对单组、已知方差的正态数据，而 Table 1 是两组设定，能否用补充材料解决 Table 1 的两处不一致待确认。
- 原待办第 1 条（compare reference_impl.R against it）和第 3 条（compare the supplement's z_{1-c/2} search with reference_impl.R）内容高度重叠。我保留为两条，分别写成整体对比和搜索方法对比。
- binary 和 survival 原记录写 research extension，我在缺口里注明为可选，没有放进待办。

## A4
- survival 缺口的原文把 psborrow2 Exp/WeibPH/PWE 和 hdbayes、BayesFBHborrow、Murray JAGS 一起称为 different definitions。psborrow2 的 survival 路径和我们 binary 引擎同属 psborrow2 写法，它算不算“不同定义”待确认。
- 原待办“decide how continuous/survival are served”同时涉及两个终点，我放在 continuous 下，并在句中注明也适用于 survival，所以 survival 列表里没有这一条。
- BayesFBHborrow 只用于 survival，但按“re-vendoring 归 general”的规则放在 general。另外 ROUND1_FINDINGS.md 记录 CRAN 上已有 2.0.20（已安装 2.0.19、快照 2.0.14），重新快照取哪个版本待确认。
- ROUND1_FINDINGS.md 的“Questions for Steve”里还挂着一个问题：A4 的 chosen 应该写平台主引擎（只在 Rockfish 和 CI 上确认过）还是 Mac 上能跑的 psBayesborrow。目前按“有登记的主引擎优先”处理。

## A5
- **已处理：** RE_MA_AD_Roever 要向作者要数据的那条，按不联系作者的决定标为暂不做。
- A5 survival：Jiayue 的 survival rMAP 用的是 PWE 还是 AFT、是不是 T5-5 里说的那个“学生”移植，来源没有说。
- RE_MA_AD_Roever 那条待办要向作者要数据，与 ROUND1_FINDINGS 决定第 7 条（不给方法作者发邮件）冲突，需要 Steve 决定是否保留。
- T3-2 同时涉及 binary、continuous 和 count，按“放在主要终点”的规则放在了 binary 下。

## A6
- **已处理：** 对比运行的日期按文件改为 2026-10-20；γ 的出处已核实（Simulation/7 默认 0.8，Simulation/9 默认 0.75，EB_rMAP_func.R 里没有写死）；own_projects 评级表已更新。
- compare_result.json 记录的运行时间是 2026-10-20 09:30 EDT，ROUND1_FINDINGS 也把这次比较记在 2026-10-20，而 status.json 的 validation_evidence 写的是 2026-10-19，日期需要统一。
- status.json 和 README 说 γ = 0.75 在 WAIC_gated/func/EB_rMAP_func.R 里，但仓库里这个函数文件（code/steve_waic_gated/ 和 own_projects/WAIC_gated/func/ 两份副本相同）本身不含 γ 的取值，γ 由调用方传入；0.75 是 own_projects/WAIC_gated/Simulation/9/main_script.R 里 cutoff_1 的默认值（Simulation/7 的默认值是 0.8）。“0.75 在哪个文件”需要核对。
- own_projects/README.md 的评级表还写着 A6 binary“没有和作者 EBrmap 核对，WEAK”，而 status.json（2026-10-20 比较之后）写的是 binary STRONG，评级表是旧的。
- README.md 和 runs/README.md 里还写着“核对表号（register 说 Table 4）”，而 status.json、register 和 ROUND1_FINDINGS 已确认 Table 3 = binary（γ 0.80）、Table 4 = TTE（γ 0.75），这两个 README 是旧的。
- “写 engines/ adapter”放在了 general；register 里 EB_RMAP 目前只登记了 binary，如果想按终点放，可以挪到 binary。

## A7
- **已处理：** exnexstan 的问题确认后只记在 README 里，要不要报告上游先问 Steve。
- README.md 和 runs/README.md 还写着 2016 年论文“付费墙、需要拿 PDF”，但 status.json 的待办已给出 PDF 路径，文件也确实在 stat_ai/borrowing_review/papers/27_Neuenschwander2016_EXNEX_PharmStat.pdf，README 是旧的。
- 肉瘤例子的规模和对照表说法不一：runs/README.md 写的是 Chugh 2009 的 10 个层、两个 EX 成分，和“论文附录表”比较；platform_todo_detail.md 的 T3-9b 写的是“三层（three-stratum）”例子，对照 Tables II 和 III。需要看 PDF 确认。
- exnexstan 那条要“报告给上游”，而 ROUND1_FINDINGS 决定第 7 条说包的缺陷只在 README 里记录、在 adapter 里绕过（并且不给方法作者发邮件）；还要不要给 exnexstan 报 issue 需要 Steve 定。
- ROUND1_FINDINGS 里还有一个未决问题：EXNEX 是继续用 OncoBayes2（需要把剂量项设为 0），还是在 Rockfish 上包一个修正过的 exnexstan 小模型；“选定实现”一格取决于这个决定。
- A7 的生存格依赖 A5 的 T5-5（PWE robust MAP）移植；Jiayue 正在做的 survival rMAP 是不是这份移植、是否覆盖 EXNEX 配置，来源没说。
- 原来的 covariates 缺口不属于任何终点，放进了备注。

## A8
- platform_todo_detail.md 的 T5-1 把 binary 的验收目标写成“arXiv Table 2”，status.json 和 README 写的是“正文 Table 2”（期刊/PMC 版），两版表格是否相同需要核对。
- 卡方统计量是否缩放，说法不一：T5-1 的备注说“正文未缩放、SI 缩放”，A8 README 说“期刊/PMC 正文缩放、arXiv §2.1 未缩放”。另外 ROUND1_FINDINGS 把“只有 arXiv 正文用未缩放卡方、PMC 正文的 SI 附录 C/D 标签对调”写在 A14（Viele 2014）名下，内容看起来属于 A8（Jiang 2023），需要核对。
- Steve 的初步实现在哪里不清楚（Mac mini、Rockfish 或对话记录）。
- “Prof. Xu 指派给本科生”这条新信息放进了备注，并在实现类待办前标了“本科生负责”。

## A8b
- status.json 的 validation_evidence 写“Pan 2017 Tables 1-3”，而 runs/README.md 只把 Table 3 列为目标、明确说 Table 1 不作硬目标，Table 2（正态）只在待办里出现；验收目标以哪个为准需要确认。
- “实现 §3 设计、复现 Tables 2-3”同时涉及 binary（Table 3）和 continuous（Table 2），按 README 先 binary 的写法放在了 binary，所以 continuous 待办一栏是空的；如果希望 continuous 栏有内容，可以挪过去。

## A8c
- 原待办 'operating characteristics by simulation only (data-dependent weight)' 我放在 survival，理由是 README 说 SAMprior 的 get_OC / eval_oc_bin_2arm 只覆盖 binary 和 continuous；如果原意是三个终点都要自己做 OC 模拟，需要改放位置。
- status.json 的 validation_evidence 原文写 'binary only'，continuous 的缺口原文写 'no platform adapter or validation run'，而 validation_by_endpoint 把 continuous 记为 validated (package)（依据 WOW 用 SAMprior normMix）。我按“我们自己的核对只有 binary，continuous 只有官方包标准调用这一条依据”来写，请确认这样理解对。

## A10
- status.json 的 endpoint_gaps 没有 continuous 键；continuous 的缺口我按 README 终点表写成“代码有，但没跑过、not validated”。
- 'run smoke_test.R on Rockfish' 放在 binary，因为冒烟测试的例子是带协变量的 binary；它同时也是整行从 needs CmdStan 变成 codebase confirmed 的那一步，若希望放 general 请改。
- 'record the identifiability constraint in the register support_boundaries' 放在 binary（这条限制只针对不带协变量的 binary）；如果按“登记表条目算 general”的惯例，可以改到 general。

## A11
- continuous 记为 not run，但 2026-10-19 在这台 Mac 上跑过的 bayesDP 上游测试（122 项）包括 bdpnormal 的共轭测试，runs/README.md 也说这些测试 'covers continuous'。continuous 是否应算 validated 需要确认（validation_evidence 里已标“待确认”）。
- 'decide on method='mc'' 放在 general，因为它是对所有终点都适用的估计量选择，不属于某一个终点。
- 'save runs under runs/' 放在 general，因为 runs/README.md 列的 run 同时涉及 binary、continuous 和 survival。

## A14
- 'save runs under runs/ incl. the Viele region check' 放在 binary，因为 runs/README.md 列出的这些 run（engines 测试、Viele 区间、Viele Figure 4、退化极限）都是 binary；如果按“存 runs 属于整理文件夹”的惯例，可以改到 general。
- 'optional equivalence-test variant' 来源没说是哪个终点，我放在 binary（Viele 2014 是 binary 场景，引擎也只做 binary）。
- 改默认检验由谁拍板：status.json 的待办写 'engines/ owner'，ROUND1_FINDINGS 决定 5 写 'Changing the default is a register decision'。我两者都写了（决定属于登记表层面，改代码由 engines/ 负责人做），请确认。

## A15
- **已处理：** SPx 补充材料改为手动存进 code/journal_supplement/（vendor_packages.py 只处理 git 克隆）。
- status.json 没有 continuous 和 survival 的待办。runs/README.md 第 3 项（hdbayes 自带的 E1684/E1690 PWE 和 AFT 例子，pseudobma+）和第 4 项（sample.ensemble 抽样核对）是提议的 run，不在 todos 里，所以没有加进去。
- 'decide what the platform reports (stacked posterior, not weights)' 放在 binary（权重识别不了是在单个 binary 臂上发现的），但这个决定对所有终点的集成都适用，也可以放 general。
- A15 README 说用 scripts/vendor_packages.py 给 SPx 补充代码存快照，但 ROUND1_FINDINGS 和 B5 的待办说 vendor_packages.py 目前只处理 git 克隆、不处理期刊补充材料压缩包，所以这一步可能要先扩展脚本（已在待办里标“待确认”）。
- README 终点表把 binary 写成 'weights weakly identified'，README 的 Finding 和 ROUND1_FINDINGS 写 'not identified'；我统一写成“识别不了”，并引用了 0.24 / 1.3e-5 这两个数字。

## B1
- README 的 TODO 里有一条 status.json 没有的：决定 prior_type = 'random'（a_s 由 Dirichlet(r_s) 在预算上分配）是否在范围内。我没有加进待办，请确认要不要加。
- beastt 自带测试是用 rstan::stan_model 在运行时编译 Stan 模型（codebase/packages/beastt/tests/testthat/test-normal.R 第 9 行），不是 CmdStan；所以那条待办我写的是“要编译 Stan，可以在 Rockfish 或任何能编译 Stan 的电脑上跑”，没有套用“需要 CmdStan”的说法。
- 生存缺口：status.json 说没有 PWE / non-PH 版本，而 README 候选表写 psborrow2 的生存模型包括 Exp、Weibull PH 和 PWE，两处不一致（待确认）。
- PowerPriorEAP_Polak 那条我放在 binary（这份代码只做 binary 结局），也可以算 general（只是决定候选清单）。
- 原 notes 和 own_project_summary 讲的是同一件事（2026-10-20 的搜索结果），两栏都写了，合并时可以删掉其中一个。

## B2
- RWD_lang 的实验范围两处写法不同：own_project_use 的 scale 写 exp 16, 17, 22-27，validation_by_endpoint 和 own_projects/README.md 写 exp 16-27（待确认）。
- 原 validation_evidence 写 “binary only; continuous not covered”，指的是 engines 测试和 OC 研究；后来的 own-project audit 在 validation_by_endpoint 里把 continuous 记为 validated (package)。我合写成“engines 证据只覆盖 binary，continuous 的依据来自 RWD_lang”，请确认这样理解对。
- “validate or keep hidden psrwe sjk / cjk / bootstrap SEs” 我放在 binary（平台引擎和登记表都只有 binary），也可以算 general。

## B3
- **已处理：** 对比运行日期改为 2026-10-20；own_projects 评级表已更新；核实了 pskm_core 不把 K 传给 psrwe_est（实际总是 5 层），记在备注里。
- compare_result.json 的日期：status.json 的 validation_evidence 写 2026-10-19，文件里记录的运行时间是 2026-10-20 09:35，ROUND1_FINDINGS 也说是 2026-10-20 上午跑的（待确认）。
- own_project_use 里 “prop 0.1 falls back in exp 23 XF_YT cells” 的含义在仓库里没查到，我按原文保留并标了待确认。
- README 的 TODO 里有一条 status.json 没有的：确认 M7 适配器的说法（psrwe 3.2 按各臂人数给分臂总曲线加权，所以 RCT_Summary 里的 S_T - S_C 不等于报告的效应）。我没有加进待办。
- （我读代码时自己注意到的，不在任何来源文件里，没写进表格）code/steve_rwd_survival/PSKM.R 的 pskm_core 有参数 K，但没有传给 psrwe_est，所以分层数总是 psrwe 的默认 5 层；compare_pskm_vs_psrwe.R 两边都是 5 层，那次比较不受影响。请人核对。

## B4
- **已处理：** “问作者”的待办改成在 README 里记录代码和文档的差异，不联系作者。
- “ask the authors whether the missing Beta(1,1) base prior ...” 这条待办和 ROUND1_FINDINGS 决定 7（Steve 2026-10-19：不给方法作者发邮件）冲突，我保留了这条并标了待确认。
- “reproduce a Zhao 2025 simulation table; calibrate cutoffs ...” 我放在 binary，因为 README 点名的校准函数是 calibrate_cutoff_bin_2arm；论文是否也有 continuous 的表没查。
- 修剪界那条放在 binary（smoke test 是 binary），但 continuous 的 PS_prior.norm 用同一个 trim 参数，也可以算两个终点共用。

## B5
- own_project_use 里“稿子写检验基于 RMST、代码检验 log-HR”这句涉及 T-RECS 稿子本身；我按原文作为事实保留了，没有加任何评价，是否适合放进共享表请 Steve 决定。
- “Generalise the scripts into a function” 我放在 survival（脚本只做生存），也可以算 general。
- binary（T6-1）和 count（T6-2）的研究课题只写在缺口里，没有加成待办，因为原 todos 里没有这两条。
- 第一条待办原文写 “on Rockfish”，我按约定写成“在 Rockfish 或任何装了 CmdStan 的电脑上”；同样，runs/2 的完整网格原文写 “needs Rockfish”，我写成“要放到 Rockfish 这样的集群上跑”。

## B6
- binary 第 1 条待办（用同一份模拟数据跑 psborrow2）：smoke 数据同时有 binary 和 survival 结局，原文没说是否也要跑 survival。
- “正式 MCMC 设置”这条待办同时涉及 binary 和 survival（divergent transitions 两个终点都有），我放在了 survival 下；原文没有给出完成标准。
- endpoint_gaps 里的 psborrow2 一条涉及全部三个终点，我放进了备注，各终点的缺口里只顺带提到 psborrow2 的情况。

## B8
- **已处理：** borrowr 的两个报错只在我们的包装层里拦住，不向上游报告。
- continuous 第 2 条待办里“或者向上游报告”与 ROUND1_FINDINGS 决定 7（不给方法作者发邮件，包的缺陷在我们的适配器里绕开）可能冲突，需要 Steve 确认走哪条路。
- 要复现哪一个 ACIC 场景原文没有指定，runs/README 只说是补充材料 Figure 1 中的一个。
- ACIC 的全称（Atlantic Causal Inference Conference）是我按通行用法补的解释，源文件里没有写全称。

## B9
- 原待办第 1 条（runs/1/ 打包 MDS-1 M6 检查）和第 4 条（把 MDS-1 M6 参考运行复制进 runs/1）是同一件事，我合并成了一条。
- 论文数字复现的存放位置不一致：status.json 写存成 runs/2/，runs/README 把它列为第 3 个 run（第 2 个是闭式解与数值拟合的对照）。
- T3-8 要求重跑 RDB_006 的 run_exponential_twostep_simulation.R，而 SOURCE.md 说这个脚本除了基线风险错，还有 eps = 0.5 连续性校正和在网格上拟合 c 的问题，不能当参照；复现时用哪个脚本需要确认。
- status.json 说 Cox 版在 multi_type exp/7 的检验水平 3.2–4.4% 是名义水平（nominal），而 B10 记录同一项目 exp/7 的名义水平是 2.5%，两者是否一致需要核对。

## B10
- **已处理：** status.json 补上 binary 的验证记录：used, unchecked（只在冒烟测试里跑过一次 intFRT）。
- status.json 的 validation_by_endpoint 里没有 binary 一项，binary 的验证情况待确认。
- “选择质量的重复模拟”同时涉及 continuous 和 survival，我放在 continuous 下；“复现论文表格”同时涉及两篇论文（continuous 和 survival），我放在 survival 下。
- README 里还有一条 status.json 没有的待办：srEC_Surv 的文档说 X.pred.c 是事件模型，代码实际用 X.pred.f；我没有把它加进待办，是否补进 status.json 需要确认。
- multi_type 证据里的 “null covariate” 具体含义没有查到，保留了英文。

## B12
- **已处理：** 检查日期改为 2026-10-20；own_projects 评级表已更新；新增 WOW 版 PIP 和 MDS-1 精确参考在 75 个重复上的对照（70 个完全相同，全部在一个网格步长内）。
- validation_evidence 写的是 smoke_result.json（2026-10-19），而 smoke_result.json 和 confirm_evidence 记录的运行时间是 2026-10-20 09:33 EDT。
- own_projects/README.md 的评级表写 B12 为 WEAK（“never checked against the authors' supplement code”），status.json 的 own_project_use 写 MODERATE (continuous), flagged (binary)，需要统一。
- 重新打开的日期：README、parked/README 和 status.json 的 notes 写 2026-10-19，ROUND1_FINDINGS 把它列在 2026-10-20 Steve 的决定里。
- “save the four checks as runs/1-4/” 同时涉及 binary（run 1、2）和 continuous（run 3、4），我放在了 binary 下。
- binary 适配器那条待办的完成标准是我按 runs/README 的期望值写的，原文没有明确的完成标准。
- MDS-1 里有 M4_PIP 的参考实现（stat_ai/master_dataset/reference/run_M4_PIP.R），B12 的文件里没有提到它，是否与 PIP_functions.R 对照过需要核对。

## 2026-10-27 核实结果

表格里标“待确认”的 12 处，9 处这天读源码、PDF 和 Rockfish 上的结果查实，改进了对应的 status.json：A4（psborrow2 的生存路径和我们 binary 引擎是同一种 commensurate 定义）、A7（对照正文 Table I 和 Table III）、A8b（硬目标是 Table 3 和 Table 2，Table 1 只作软核对）、B1（psborrow2 有 PWE，但仍是比例风险）、B2（exp 16、17、22–27）、B3（“falls back”找不到出处，换成核实过的事实）、B9 三处（multi_type 的检验水平在单侧 0.025 下略高于名义水平；复现存为 runs/3；用 tan_exp_twostep() 另写脚本，不用 run_exponential_twostep_simulation.R）。

还剩 3 处：A5（Jiayue 的包是 PWE 还是 AFT，等核对 Jiayue 包的 session）、A11（bdpnormal 的共轭测试算不算 continuous 的核对，由补 continuous 方法的 session 直接和 bdpnormal 对）、B6（用同一份数据跑 psborrow2 的 PS 加权路线时只跑 binary 还是两种结局都跑，等 Steve 定）。
