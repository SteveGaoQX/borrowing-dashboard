# A6 survival / T3-5

已运行作者TTE示例及03-Sim_TTE.R指定模拟，Table4的60项已对照。PoS最大差0.003；AbsBias×1000最大差0.3；MSE×1000最大差0.1。全部在仓库建议3×MCSE尺度的描述性容差内；非事前冻结判据。

详情：../../code/survival_validation/CHECK.md；论文逐项数值与容差：../../code/survival_validation/paper_comparison/。

一条命令：Rscript codebase/methods/A6_eb_rmap/runs/4/run.R
此命令解压冻结缓存并审计/重算论文对照，不重新拟合1000次历史MCMC。加--replay可复算独立数学与冻结输入的条件检查。

Gamma rate≠1原包缺陷未掩盖；没有PWE/Weibull/患者级删失、Rockfish执行或平台engine接入；Table6真实数据按论文设定的复现未认证。全部版本、种子、诊断和原/最终结果均在模块内。
