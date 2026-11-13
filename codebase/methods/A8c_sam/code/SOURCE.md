# 来源与本地改动

本轮验证代码由Jiayue任务中的Codex于2026-11-13编写，不是论文附件原代码。它调用作者包SAMprior 3.0.0、RBesT 1.12.0，并使用独立基础R有限和/数值积分核对。仅做simulation validation，没有修改上游包或平台引擎。

- 论文：Yang et al. (2023), Biometrics 79(4):2857–2868，DOI10.1111/biom.13927。公开全文https://pmc.ncbi.nlm.nih.gov/articles/PMC10842647/；Table1 Case1和Table2的NP/SAM/Mix50数值手工转录至jiayue_validation/reference/paper_table*.csv，PP/CP未重跑。
- 包：SAMprior 3.0.0来自CRAN，RBesT 1.12.0。包版本/DESCRIPTION、审阅用函数反解析保存于reference；不把反解析文件作为替代包安装入口。
- 平台函数：从SteveGaoQX/borrowing-dashboard读取，只读原样快照在jiayue_validation/reference/dashboard/，16个Git blob SHA见reference/SOURCES.json。check_engines.R调用这些原函数；不是全仓库testthat测试。
- check_independent.R：新写的Beta-Beta有限和、二项尾概率精确枚举；正态共轭混合更新及外层一维积分，不调用SAMprior内部计算作为独立答案。
- run_seeded_simulations.R：固定seed20261113，32场景各2000次，逐试验调用官方post_summary函数，保留64000套输入和后验概率。

## 与论文/原环境的差别

正文5%规则重新校准各方法阈值；未取得作者SI原阈值、原始历史样本或seed。Binary固定xh=120/nh=300，官方OC以信息先验均值121/302作theta_h；continuous按官方解析引擎使用已知sigma=3，没有每次重估sigma。上述设置在params.json内公开，不能声称原环境逐位重放。SI下载未取得有效PDF，因此未引用未读取的阈值。

不改模型追数：SAM32项按3倍论文MCSE全部通过；continuous辅助NP/Mix50的8项差异继续保留。MDS-1未取得外部输入，生存OC暂缓。

## 本次目录整理改动

把原交付scripts移至code/jiayue_validation；通过common.R统一方法根目录、reference路径及runs编号映射；汇总改放runs/9；增加run_all、每run入口、结构化expected/actual与逐项CHECK、状态及认领。数值方法、先验、seed和容差不因目录整理改变。新旧数值一致性会在交付审计中核对。没有改codebase/packages、CHECKLIST或共享表。
