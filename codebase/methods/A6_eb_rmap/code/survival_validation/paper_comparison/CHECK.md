# Table 4：60项对照完成

来源：Zhang et al. (2023), DOI10.1002/pst.2315，Section3.3/Table4及表注；2026-11-12浏览器学校Full Access读取。
https://onlinelibrary.wiley.com/doi/full/10.1002/pst.2315#pst2315-tbl-0004

对照5个hazard×4方法×3指标。最大差：PoS0.003（0.3个百分点），AbsBias×1000为0.3，MSE×1000为0.1。论文表注明确后两项乘1000。全部60项落在3×MCSE加印刷舍入容差内，详见Table4_MCSE_assessment.csv。规则、近似和限制在MCSE_summary.json。

此容差评估沿用仓库CONTRIBUTING的3×MCSE建议，取得原表之后才执行，不声称是预注册的验收阈值。没有为贴近原表重拟合或调参。论文未给未舍入结果或与本运行的协方差，因此不进行虚假的逐位一致或精确联合显著性宣称。Bias/MSE的MCSE由本地1000个估计值计算；MSE的标准误采用平方误差近似，保留作者MSE=Bias²+样本方差的汇总。

结论：指定指数生存模拟结果与论文Table4数值一致到Monte Carlo精度尺度，支持近似复现；不代表期刊Table6真实数据、全部survival参数或平台engine已验证。

重算：python3 compare_table4.py；python3 assess_table4.py（可从任意目录用脚本完整路径）。
