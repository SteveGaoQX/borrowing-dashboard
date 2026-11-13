# A8c reproducible validation runs

本轮编号1—9的内容、命令和限制见方法README。每个完成的run有input.json、params.json（含seed）、expected.json、actual.json、CHECK.md及run.R。runs/3明确NOT_RUN，五个记录文件描述缺资料，不是通过结果。

重跑全部：`Rscript codebase/methods/A8c_sam/code/jiayue_validation/run_all.R --fresh`。

原提案中的binary公式/后验核对及Table1 Case1已归档，Table2 SAM列已补；MDS-1待取得外部资料。生存Table S4与OC按Steve最新安排暂缓。辅助方法差异保留于runs/9。
