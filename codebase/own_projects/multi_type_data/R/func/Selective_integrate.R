library(SelectiveIntegrative)
library(here)
RMST.surv <- SelectiveIntegrative:::RMST.surv
RMST      <- SelectiveIntegrative:::RMST

source(here("R", "func", "SrEC_orginal_func.R"))
# —— 新版 run_SelectiveIntegrative —— 
# 只接收 covs，一次性配置所有预测器名称
# 辅助函数：专门用于提取特定 tau 的 RMST 差值
get_rmst_at_tau <- function(fit_obj, method_slot, target_tau) {
  # fit_obj: srEC_Surv 的返回对象
  # method_slot: "aipcw.RCT", "aipcw", "aipcw_lasso"
  
  est_matrix <- fit_obj[[method_slot]]$est
  
  # 找到最接近 target_tau 的行（防止浮点数误差，虽然通常是精确匹配）
  idx <- which.min(abs(est_matrix[, "tau"] - target_tau))
  
  # 返回该行的 RMST Difference
  return(est_matrix[idx, "RMST"])
}

run_SelectiveIntegrative <- function(data, cutpts_acw, covs = c("X"), rmst_tau) {
  
  
  
  # 1. 数据准备
  
  # 确保 cutpts_acw 包含目标 tau，且是排序的
  
  # 注意：srEC_Surv 内部通常使用 k_grid 作为评估点
  
  # 我们强制让 k_grid 的最后一个点是我们关心的 rmst_tau
  
  my_grid <- sort(unique(c(cutpts_acw[cutpts_acw < rmst_tau], rmst_tau)))
  
  
  
  # Split Data
  
  data_rt <- subset(data, E == 0) # RCT
  
  data_ec <- subset(data, E == 1) # External Control
  
  
  
  
  
  
  
  names(data_rt)[names(data_rt) == "time"]  <- "Y"
  
  names(data_rt)[names(data_rt) == "event"] <- "D"
  
  
  
  data_rt$A <- data_rt$Z
  
  
  
  
  
  names(data_ec)[names(data_ec) == "time"]  <- "Y"
  
  names(data_ec)[names(data_ec) == "event"] <- "D"
  
  # Rename columns appropriately for srEC_Surv
  
  # 使用 transform 避免直接修改原 dataframe 造成副作用
  
  # data_rt <- transform(data_rt, 
  
  #                      Y = time, 
  
  #                      D = event, 
  
  #                      A = Z) # RCT 中 A 就是 Z
  
  # 
  
  # data_ec <- transform(data_ec, 
  
  #                      Y = time, 
  
  #                      D = event) 
  
  # 注意：EC 数据通常不需要手动加 A=0，srEC_Surv 内部 rbind 时会自动处理 A=0
  
  
  
  # 2. 协变量定义 (CRITICAL FIX)
  
  # R模型: 预测属于 RCT 还是 EC。只应该用基线协变量 X，不能用 Z (治疗)，
  
  # 因为 EC 全是 control，加了 Z 会导致过拟合/分离。
  
  covs.R <- covs 
  
  
  
  # A模型: 倾向性评分模型 P(A=1|X)。只用 X。
  
  covs.A <- covs 
  
  
  
  # Censoring & Event 模型: 通常包含 A 和 X。
  
  # srEC_Surv 参数 X.pred.f 通常指 "Base covariates + Treatment"
  
  # 这里我们传入 covs (X)，srEC_Surv 内部会自动把 'A' 加进去 (基于你之前的代码展示)
  
  # 如果 srEC_Surv 内部不自动加 A，则用 c("A", covs)。
  
  # 假设 srEC_Surv 内部逻辑是 paste0('R + A +', covs) 或类似，稳妥起见：
  
  covs.c <- covs # 删失模型
  
  covs.f <- c("A", covs) # 结果模型 (包含治疗变量)
  
  
  
  # 3. 运行模型
  
  # 捕获可能的错误，防止单次运行失败导致崩溃
  
  result <- srEC_Surv(
    
    data_rt  = data_rt,
    
    data_ec  = data_ec,
    
    k_grid   = my_grid, 
    
    X.pred.R = covs.R,
    
    X.pred.A = covs.A,
    
    X.pred.c = covs.c,
    
    X.pred.f = covs.f
    
  )
  
  
  
  
  
  if (is.null(result)) return(list(error = TRUE))
  
  
  
  # Fallback logic
  
  if (length(result$subset.idx) == 0) {
    
    result$aipcw        <- result$aipcw.RCT
    
    result$aipcw_lasso  <- result$aipcw.RCT
    
  }
  
  
  
  # 4. 提取结果 (只提取针对 rmst_tau 的点估计)
  
  est_RCT   <- get_rmst_at_tau(result, "aipcw.RCT", rmst_tau)
  
  est_ACW   <- get_rmst_at_tau(result, "aipcw", rmst_tau)
  
  est_LASSO <- get_rmst_at_tau(result, "aipcw_lasso", rmst_tau)
  
  
  
  # 返回精简结果
  
  list(
    
    point_est = c(RCT = est_RCT, ACW = est_ACW, LASSO = est_LASSO),
    
    borrow_num = length(result$subset.idx),
    
    error = FALSE
    
  )
  
}

compute_SI_boot <- function(data, cutpts_acw, 
                            covs = c("X"), rmst_tau, 
                            B = 100, seed = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  # 仅保留大于 0 的切点
  cutpts_acw <- cutpts_acw[cutpts_acw > 0]
  # 1. 原始数据的点估计 (Point Estimation)
  fit0 <- run_SelectiveIntegrative(data, cutpts_acw, covs, rmst_tau)
  
  if(fit0$error) stop("Initial run failed on original data.")
  
  # 2. Bootstrap 准备
  idx_Z <- which(data$Z == 1 & data$E == 0) # RCT Treated
  idx_C <- which(data$Z == 0 & data$E == 0) # RCT Control
  idx_E <- which(data$E == 1)               # External Control
  
  nt <- length(idx_Z)
  nc <- length(idx_C)
  ne <- length(idx_E)
  
  message(paste0("Starting Bootstrap (B=", B, ")..."))
  
  # 3. Bootstrap 循环
  # 使用 lapply 并直接合并为矩阵
  boot_res_list <- lapply(seq_len(B), function(b) {
    
    # 简单的进度提示
    if (b %% 10 == 0) cat(".") 
    
    # Stratified Resampling
    boot_idx <- c(
      sample(idx_Z, nt, replace = TRUE),
      sample(idx_C, nc, replace = TRUE),
      sample(idx_E, ne, replace = TRUE)
    )
    
    # 运行估计
    bf <- run_SelectiveIntegrative(data[boot_idx, ], cutpts_acw, covs, rmst_tau)
    
    # 如果出错，返回 NA 行
    if (bf$error) {
      return(c(RCT = NA, ACW = NA, LASSO = NA))
    } else {
      return(bf$point_est)
    }
  })
  cat("\nDone.\n")
  
  # 4. 整理结果
  # 转成 Matrix: 行是 Bootstrap 样本，列是方法 (RCT, ACW, LASSO)
  boot_samples <- do.call(rbind, boot_res_list)
  
  # 移除可能的 NA 行 (Failed runs)
  na_count <- sum(apply(boot_samples, 1, anyNA))
  if (na_count > 0) {
    warning(paste(na_count, "bootstrap samples failed and were removed."))
    boot_samples <- na.omit(boot_samples)
  }
  
  # 5. 返回结果
  # 包含：原始点估计、借用数量、以及完整的 Bootstrap 分布矩阵
  structure(list(
    point_est = fit0$point_est,
    borrow_num = fit0$borrow_num,
    boot_samples = boot_samples, # 这里存下了 B 个样本的分布
    rmst_tau = rmst_tau,
    B_requested = B,
    B_successful = nrow(boot_samples)
  ), class = "SI_Result")
}
