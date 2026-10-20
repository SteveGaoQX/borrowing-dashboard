
library(dplyr)
library(survival)
library(psrwe)

library(dplyr)
library(survival)
library(psrwe)

# ===== 1. 辅助函数：计算 RMST (AUC) =====
# 改进：增加稳健性，确保 tau 后的截断逻辑正确
rmst_from_surv <- function(fit, tau) {
  # 提取时间和生存率
  time_vec <- fit$time
  surv_vec <- fit$surv
  
  # 如果没有事件，直接返回 tau (因为 surv=1)
  if (length(time_vec) == 0) return(tau)
  
  # 构造 (0, 1) 起点
  times <- c(0, time_vec)
  survs <- c(1, surv_vec)
  
  # 截断到 tau
  # 找到 tau 之前的所有时间点
  idx <- which(times <= tau)
  times_sel <- times[idx]
  survs_sel <- survs[idx]
  
  # 如果最后一个时间点小于 tau，需要补齐到 tau
  # 此时生存率保持为最后一个观察到的生存率
  if (tail(times_sel, 1) < tau) {
    times_sel <- c(times_sel, tau)
    survs_sel <- c(survs_sel, tail(survs_sel, 1))
  } else {
    # 如果刚好有事件在 tau 发生或超过 tau，截断
    # 注意：survfit 默认是右连续的，但在计算 RMST 时，
    # 我们通常计算的是左侧矩形面积或梯形。
    # 标准做法：Step function integration.
    # 只要确保 timeline 截止在 tau 即可。
  }
  
  # 计算矩形面积 (Step function integration)
  # 宽: diff(times), 高: survs (前一个时间点的生存率)
  dt <- diff(times_sel)
  ss <- survs_sel[-length(survs_sel)]
  
  sum(ss * dt)
}


# ===== 2. 核心计算函数 (单次估计) =====

pskm_core <- function(data,prop_borrow,K=4,  tau , covariates = "X") {
  
  # --- Step 1: PS stratification & borrowing ---
  n_e <- sum(data$E == 1)                     # external sample size
  total_borrow <- round(prop_borrow * n_e)    # borrowing amount
  data$group <- ifelse(data$E == 0, "current", "rwd")
  data$arm <- ifelse(data$Z == 0, "control", "treatment")
  data$group <- as.factor(data$group)
  data$arm <- as.factor(data$arm)
  
  # ---- 使用 covariates 参数 ----
  dta_ps_rct <- psrwe::psrwe_est(
    data,
    ps_method = "logistic",
    v_covs = covariates,
    v_grp = "group", cur_grp_level = "current",
    v_arm = "arm", ctl_arm_level = "control"
  )
  
  ps_bor_rct <- suppressWarnings({
    psrwe::psrwe_borrow(dta_ps_rct, total_borrow = total_borrow, method = "distance")
  })
  
  df_w <- ps_bor_rct$data
  # --- 找出 NA strata 行 ---
  na_rows <- which(is.na(df_w$`_strata_`))
  if (length(na_rows) > 0) {
    dropped <- df_w[na_rows, , drop = FALSE]
    
    # 统计每个 group 被删的数量
    drop_summary <- table(dropped$group, useNA = "ifany")
    
    # 打印信息
    # message("Dropped ", nrow(dropped), " rows with NA in `_strata_`.")
    # print(drop_summary)
    
    # 真正丢掉这些行
    df_w <- df_w[-na_rows, , drop = FALSE]
  }
  # --- Step 1: 准备 strata 列 ---
  df_w$`_strata_` <- trimws(as.character(df_w$`_strata_`))
  alpha_map <- ps_bor_rct$Borrow[, c("Stratum", "Alpha")]
  colnames(alpha_map) <- c("_strata_", "alpha")
  alpha_map$`_strata_` <- trimws(as.character(alpha_map$`_strata_`))
  
  # --- Step 2: 检查不匹配 ---
  mismatch <- setdiff(df_w$`_strata_`, alpha_map$`_strata_`)
  if (length(mismatch) > 0) {
    stop("Strata mismatch found: ", paste(mismatch, collapse = ", "))
  }
  
  # --- Step 3: 确认 strata 列存在 ---
  strat_col <- intersect(c("_strata_", "strata", "Stratum"), names(df_w))[1]
  if (is.na(strat_col)) {
    stop("No strata column found. Names: ", paste(names(df_w), collapse = ", "))
  }
  
  # --- Step 4: 检查 NA ---
  na_count <- sum(is.na(df_w[[strat_col]]))
  if (na_count > 0) {
    stop("NA values found in strata column (", strat_col, "): count = ", na_count)
  }
  
  # --- Step 5: merge ---
  df_w <- merge(df_w, alpha_map, by = "_strata_", all.x = TRUE)
  
  
  df_w <- df_w %>% rename(stratum = `_strata_`)
  df_w$w <- ifelse(df_w$group == "rwd", df_w$alpha, 1)
  
  ext_weight_avg <- mean(df_w$w[df_w$group == "rwd"], na.rm = TRUE)
  
  # --- Step 2: Weighted KM per stratum ---
  km_list <- list()
  for (s in unique(df_w$stratum)) {
    d_str <- subset(df_w, stratum == s)
    if (nrow(d_str) == 0) {
      stop("Stratum ", s, " is empty.")
      next
    }
    fit <- tryCatch(
      survfit(Surv(time, event) ~ Z, data = d_str, weights = w),
      error = function(e) NULL
    )
    km_list[[as.character(s)]] <- fit
  }
  
  # --- Step 3: Compute RMST difference per stratum ---
  delta_k <- numeric(length(km_list))
  n_treat_k <- numeric(length(km_list))
  
  for (i in seq_along(km_list)) {
    fit <- km_list[[i]]
    # if (is.null(fit)) next
    rmst_ctrl <- rmst_from_surv(fit[which(names(fit$strata) == "Z=0")], tau)
    rmst_trt  <- rmst_from_surv(fit[which(names(fit$strata) == "Z=1")], tau)
    delta_k[i] <- rmst_trt - rmst_ctrl
    d_str <- subset(df_w, stratum == names(km_list)[i])
    n_treat_k[i] <- sum(d_str$E == 0)
  }
  
  # --- Step 4: Combine ---
  w_k <- n_treat_k / sum(n_treat_k)
  phi_hat <- sum(w_k * delta_k)
  
  list(
    phi_hat = phi_hat,
    delta_k = delta_k,
    weight_k = w_k,
    ext_weight_avg = ext_weight_avg
  )
}

# ===== 3. 主流程 (含 Bootstrap) =====
pskm_rmst <- function(data, prop_borrow, 
                      tau = NULL,           # 用户可直接指定 tau
                      RMST_quantile = 0.5,  # 如果 tau 为 NULL，则用分位数计算
                      K = 5, 
                      n_boot = 1000, 
                      covariates = "X", 
                      seed = NULL,
                      debug_dir = NULL) {
  
  if (!is.null(seed)) set.seed(seed)
  
  # --- 1. 确定 Tau ---
  # 改进逻辑：如果用户没传 tau，才自动计算；否则信赖用户输入
  if (is.null(tau)) {
    data_C <- filter(data, C == 1) # Control
    data_E <- filter(data, E == 1) # External
    data_T <- filter(data, Z == 1) # Treatment
    
    tau_max_C <- max(data_C$time, na.rm=TRUE)
    tau_max_E <- max(data_E$time, na.rm=TRUE)
    tau_max_T <- max(data_T$time, na.rm=TRUE)
    
    # 取三者最小值的某分位数，防止外推太远
    tau_calc <- min(tau_max_C, tau_max_E, tau_max_T) * RMST_quantile
    message(sprintf("Tau not specified. Auto-calculated tau = %.4f (quantile %.2f)", 
                    tau_calc, RMST_quantile))
    tau <- tau_calc
  } else {
    # 简单的 sanity check
    # message(sprintf("Using user-specified tau = %.4f", tau))
  }
  
  # --- 2. Point Estimation ---
  core_res <- pskm_core(data, prop_borrow, K = K, tau = tau, covariates = covariates)
  phi_hat  <- core_res$phi_hat
  
  # --- 3. Bootstrap ---
  phi_boot <- numeric(0) # 初始化为空
  
  if (n_boot > 0) {
    # 预分配
    phi_boot <- rep(NA_real_, n_boot)
    
    # 拆分数据以便分层抽样 (Stratified Bootstrap)
    # 保证 Treatment, Control(Current), Control(External) 结构不变
    treat_int <- data[data$Z == 1 & data$E == 0, ]
    ctrl_int  <- data[data$Z == 0 & data$E == 0, ]
    ctrl_ext  <- data[data$E == 1, ]
    
    n_tr <- nrow(treat_int)
    n_ci <- nrow(ctrl_int)
    n_ce <- nrow(ctrl_ext)
    
    # 使用 pbapply 显示进度条 (可选，如果有安装)
    # 这里用普通 for loop
    for (b in seq_len(n_boot)) {
      # Resampling with replacement
      tr_b <- treat_int[sample(n_tr, replace = TRUE), ]
      ci_b <- ctrl_int [sample(n_ci, replace = TRUE), ]
      ce_b <- ctrl_ext [sample(n_ce, replace = TRUE), ]
      
      boot_data <- bind_rows(tr_b, ci_b, ce_b)
      
      # 捕获可能的错误 (如 bootstrap 导致某层为空)
      res <- tryCatch(
        pskm_core(boot_data, prop_borrow, K = K, tau = tau, covariates = covariates),
        error = function(e) {
          # 仅在 debug 模式下记录错误
          if (!is.null(debug_dir)) {
            msg <- conditionMessage(e)
            saveRDS(list(b=b, msg=msg, data=boot_data), 
                    file.path(debug_dir, paste0("fail_", b, ".rds")))
          }
          return(NULL)
        }
      )
      
      if (!is.null(res)) {
        phi_boot[b] <- res$phi_hat
      }
    }
  }
  
  # --- 4. 结果整理 ---
  # 移除 bootstrap 中的 NA
  valid_boot <- phi_boot[!is.na(phi_boot)]
  n_fail <- n_boot - length(valid_boot)
  
  if (n_fail > 0 & n_boot > 0) {
    warning(sprintf("Bootstrap failed in %d iterations.", n_fail))
  }
  
  # 返回 List，不计算 CI，留给后续处理
  structure(list(
    tau = tau,
    phi_hat = phi_hat,              # 点估计
    phi_boot = valid_boot,          # Bootstrap 样本分布
    prop_borrow = prop_borrow,
    details = list(                 # 额外信息，方便检查
      delta_k = core_res$delta_k,
      weight_k = core_res$weight_k,
      ext_weight_avg = core_res$ext_weight_avg
    )
  ), class = "pskm_result")
}


















