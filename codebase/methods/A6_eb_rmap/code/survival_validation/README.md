# A6 survival 验证与论文 Table 4 对照

本提交只负责A6指数生存，不包含binary/MDS-1或continuous新验证。指定模拟已完成，论文Table4共60项对照完成。先读CHECK.md及paper_comparison/CHECK.md。

## 一条命令检查交付

在仓库根目录运行：

    Rscript codebase/methods/A6_eb_rmap/runs/4/run.R

它解压冻结输入缓存、检查文件与已保存验证结果，并重新计算60项论文对照及MCSE评估。它不重新运行历史MCMC。

复算独立Gamma参考和冻结模拟的条件检查：

    Rscript codebase/methods/A6_eb_rmap/runs/4/run.R --replay

需RBesT 1.12.0、rstan 2.32.7、dplyr、tibble、jsonlite、posterior及Python3；完整版本见results/sessionInfo.txt。作者函数从固定源文件加载，不是安装EBrmap后的命名空间测试。

## 输入、模型和结果

作者03-Sim_TTE.R：历史暴露5/10/15/20人年，历史风险0.4；当前暴露30人年，风险0.3/0.4/0.5/0.6/0.7，每场景1000次。每次seed=s+712，重新生成历史事件并拟合MAP。gMAP的执行设置为截距N(0,10²)、tau~HalfNormal(.5)；宽先验中心取MAP中位数、rate=1。EB预测门槛.75；成功定义P(hazard<.5)>.9；每方法20000后验样本，以样本中位数估计。四种方法：EB、MAP、rMAP50、VagueOnly。VagueOnly的先验中心也源于历史MAP，不称其绝对无历史信息。

results/TTESim_final.csv是最终汇总；TTE_replicate_results_final.csv是20000项方法结果；TTE_simulation.png是图。原默认结果保留，唯一诊断精化是第691次adapt_delta=.99，模型和数据不变、20个决策不变。

reference/与SOURCE.json记录22份固定来源；runtime_evidence.zip保存1000份紧凑MAP/RNG/历史数据及精化证据，运行入口自动解压。原始大型MCMC抽样及完整EM候选轨迹不上传；不是完整安装镜像。

## 完整从头重拟合

请在本模块的新副本中运行，清空该副本runs/replicate_*、refinements及依赖结果，并保留runs/example输入；原记录不要覆盖。依次运行prepare_example.R、check_gamma.R、run_tte_simulation.R、check_cache.R、check_simulation.R、refine_diagnostic.R、check_simulation.R --final、check_vignette.R、finalize.R。此流程会重写结果，可能耗时较长。refine_diagnostic.R的691编号仅针对本次原运行，不是通用自动诊断策略，跨机器重新拟合后需先审阅全部诊断。finalize.R是原归档脚本，会生成旧PENDING模板；随后应重新运行paper_comparison/compare_table4.py与assess_table4.py，以当前论文对照为准。重跑后需要重新生成哈希清单，不能把旧清单当作新运行证明。

## 范围限制

本模块的包文档真实数据示例宽先验.38、重新拟合权重.49，与期刊Section4的固定两Gamma近似/宽先验.42/权重.54不同，不宣称已复现Table6。原Gamma rate≠1构造缺陷另行记录并检查了本地修正包装。平台adapter、Rockfish复核及其他生存模型均不属于本提交完成结论。
