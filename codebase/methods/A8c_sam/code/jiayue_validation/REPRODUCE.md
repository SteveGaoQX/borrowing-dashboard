# 复算说明

在能加载SAMprior3.0.0、RBesT1.12.0及jsonlite的R环境，仓库根目录运行：

Rscript codebase/methods/A8c_sam/code/jiayue_validation/run_all.R --fresh

--fresh仅重新计算本方法runs/4—7的校准缓存，不删除他人的文件。完整运行包括重新校准、解析OC、64000套固定种子模拟、独立公式检查和逐run记录。日常不改变模型或包版本时也可省略--fresh使用保存阈值。结果写回本方法runs/1—9，原哈希不适用于重跑后新生成的文件。

如果依赖在其他已有库中，可先设置SAM_VALIDATION_LIB；本包不包含R库、不自动下载或安装。单独运行runs/<编号>/run.R可重算相应任务组，包含已归档依赖及必要的汇总步骤。runs/3缺MDS-1真实资料，不能执行。1/2/8共用引擎检查；5/6/7共用continuous三组计算；具体调度见run_all.R。

只读审计：python3 codebase/methods/A8c_sam/code/jiayue_validation/verify.py。哈希审计是原交付的完整性检查，不代替重跑、模型审查或Rockfish复核。

与论文的差别：按正文重新校准5%阈值；continuous已知sigma=3；binary theta_h=121/302。未取得SI原阈值、历史原始样本或作者seed。SAM列通过本轮MCSE判据，辅助方法差异保留，survival暂缓。
