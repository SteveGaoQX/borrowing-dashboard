library(dplyr)
library(survival)

TAN_method_org <- function(data, c_adj_TAN) {
  # 1) Fit Cox on external vs control (Z==0) to get beta_z
  data_C_RWD <- data %>% filter(Z == 0)
  cox_C_RWD_model <- coxph(Surv(time, event) ~ E, data = data_C_RWD)
  beta_z <- coef(cox_C_RWD_model)["E"]
  
  # 2) Compute weight for all E==1 (external) subjects
  w_TAN <- exp(-c_adj_TAN * abs(beta_z))
  
  # 3) Attach weights: external gets w_TAN, everyone else 1
  data2 <- data
  data2$w <- ifelse(data2$E == 1, w_TAN, 1)
  
  # 4) Fit hybrid Cox on treatment vs non-treatment, using these weights
  hybrid_model <- coxph(Surv(time, event) ~ Z, data = data2, weights = w)
  
  # 5) Extract estimate and SE for log-HR of Z
  beta_h <- coef(hybrid_model)["Z"]
  se_h   <- sqrt(vcov(hybrid_model)["Z","Z"])
  z_alpha <- qnorm(0.975)
  
  # 6) 95% CI
  lower_bound <- beta_h - z_alpha * se_h
  upper_bound <- beta_h + z_alpha * se_h
  
  # 7) Decision rule
  decision <- (upper_bound < 0)
  
  list(
    decision    = decision,
    upper_bound = upper_bound,
    w_TAN       = w_TAN,
    hybrid_model = hybrid_model
  )
}

TAN_method <- function(data, c_adj_TAN, rmst_tau, power_eta) {
  
  require(survival)
  require(dplyr)
  
  # =========================================================
  # 1. 计算权重 (Weight Calculation)
  # =========================================================
  # Fit Cox on external vs control (Z==0) to get beta_z
  data_C_RWD <- data %>% filter(Z == 0)
  
  # E=1 (External), E=0 (Concurrent)
  cox_C_RWD_model <- coxph(Surv(time, event) ~ E, data = data_C_RWD)
  beta_z <- coef(cox_C_RWD_model)["E"]
  
  # Compute weight
  w_TAN <- exp(-c_adj_TAN * abs(beta_z))
  
  # Attach weights
  data2 <- data
  data2$w <- ifelse(data2$E == 1, w_TAN, 1)
  
  # =========================================================
  # 2. 拟合 Hybrid Cox 模型 & 提取统计量
  # =========================================================
  # Fit hybrid Cox on treatment (Z=1) vs control (Z=0)
  hybrid_model <- coxph(Surv(time, event) ~ Z, data = data2, weights = w)
  
  beta_h <- coef(hybrid_model)["Z"]
  se_h   <- sqrt(vcov(hybrid_model)["Z","Z"])
  
  # [重点] 计算 Wald Z-score
  # 负值代表 Treatment 有效 (Hazard Ratio < 1)
  z_score_obs <- beta_h / se_h
  
  # =========================================================
  # 3. 决策 (基于传入的 power_eta)
  # =========================================================
  # 假设 power_eta = 0.975 (即单侧 alpha = 0.025)
  # 我们需要 Z < qnorm(0.025) = -1.96
  alpha_level <- 1 - power_eta
  z_crit <- qnorm(alpha_level) 
  
  decision <- z_score_obs < z_crit
  
  # =========================================================
  # 4. 计算 RMST Difference (用于 Bias/MSE)
  # =========================================================
  # 必须用 survfit + summary 得到准确积分
  new_data <- data.frame(Z = c(0, 1)) 
  sf <- survfit(hybrid_model, newdata = new_data)
  
  # 1. 使用 summary 生成统计量 (包含 table 组件)
  sf_summary <- summary(sf, rmean = rmst_tau)
  
  # 2. 提取表格矩阵
  # 注意：这里必须是 sf_summary$table，这才是真正的矩阵数据
  stats_matrix <- sf_summary$table
  
  # 3. 动态寻找 RMST 列 (防止列名是 "*rmean" 还是 "rmean" 的差异)
  # grep 会返回包含 "rmean" 字符串的列的索引
  rmst_col_idx <- grep("rmean", colnames(stats_matrix))
  
  if (length(rmst_col_idx) == 0) {
    stop("无法在 summary table 中找到 rmean 列，请检查 rmst_tau 参数是否正确传入")
  }
  
  # 4. 提取数值 (Z=0 是第一行, Z=1 是第二行)
  rmst_vals <- stats_matrix[, rmst_col_idx]
  
  est_diff_mean <- rmst_vals[2] - rmst_vals[1] # T - C
  
  # =========================================================
  # 5. 输出
  # =========================================================
  list(
    decision    = decision,       # 单次 simulation 的决策结果
    est_diff    = est_diff_mean,  # 用于算 Bias/MSE
    estimate_mean = beta_h,
    estimate_se = se_h,
    z_score     = z_score_obs,    # [核心] 用于后续 Calibrate Type I Error
    w_TAN       = w_TAN           # 记录权重用于诊断
  )
}