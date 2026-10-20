#!/usr/bin/env Rscript

# ==============================================================================
# 1. 参数解析 (Argument Parsing)
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)

# [DEBUG] 打印接收到的参数
if (length(args) > 0) {
  message("----------------------------------------------------------------")
  message("[DEBUG] Received Args:")
  print(args)
  message("----------------------------------------------------------------")
}

# 检查参数数量 (至少需要前 9 个基础参数)
if (length(args) < 9L) {
  stop(paste("Expected at least 9 args:",
             "seed, ntrial, n, n.t, n_h, theta_h, theta_c, theta_t, exp_id"))
}

# --- 必需参数 ---
seed_val <- as.integer(args[1])  # 随机种子
ntrial   <- as.integer(args[2])  # 模拟次数
n        <- as.integer(args[3])  # 当前 Control 样本量
n.t      <- as.integer(args[4])  # 当前 Treatment 样本量
n_h      <- as.integer(args[5])  # 历史样本量
theta_h  <- as.numeric(args[6])  # 历史响应率
theta_c  <- as.numeric(args[7])  # 当前 Control 响应率
theta_t  <- as.numeric(args[8])  # 当前 Treatment 响应率
exp_id   <- args[9]              # 实验ID (用于输出文件夹命名, e.g., "1")

suppressPackageStartupMessages({
  library(RBesT)
  library(tidyverse)
  library(SAMprior)
  library(here)
})


# --- 可选参数 (带默认值) ---
# Arg 10: Cutoff (EB)
cutoff_1 <- if (length(args) >= 10) as.numeric(args[10]) else 0.75
# Arg 11: Delta3 (SAM)
delta3   <- if (length(args) >= 11) as.numeric(args[11]) else 0.15
# Arg 12: Random Historical Data Switch
random_hist_data <- if (length(args) >= 12) as.logical(args[12]) else TRUE

# --- 内部固定参数 (根据要求设置为默认) ---
method.w   <- 'LRT'
prior.odds <- 1
# Uniform prior (Weak)
nf.prior   <- RBesT::mixbeta(c(1, 1, 1)) 

# 计算 Effect Size
effect <- theta_t - theta_c

message(sprintf("[CONFIG] Theta_C: %.3f | Theta_T: %.3f | Effect: %.3f", theta_c, theta_t, effect))
message(sprintf("[CONFIG] N: %d | N_T: %d | N_H: %d", n, n.t, n_h))


# ==============================================================================
# 2. 依赖加载与路径设置
# ==============================================================================


# --- 路径自动定位函数 (Adapted for WAIC_gated structure) ---

get_current_file <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", ca, value = TRUE)
  if (length(fa)) return(normalizePath(sub("^--file=", "", fa)))
  if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(normalizePath(p))
  }
  if (!is.null(sys.frame(1)$ofile)) return(normalizePath(sys.frame(1)$ofile))
  return(getwd())
}

get_project_paths <- function(current_file, eid) {
  # 1. 获取脚本目录 (e.g., .../WAIC_gated/Simulation/1)
  script_dir <- if (is.null(current_file)) getwd() else dirname(current_file)
  
  # 2. 定位 Project Root (.../WAIC_gated)
  # 逻辑: 向上回退直到找到 "Simulation" 的父级，或者直接回退两级
  # 假设结构: Root -> Simulation -> ID -> script.R
  
  if (grepl("Simulation", script_dir)) {
    # 截取到 Simulation 之前
    root_dir <- sub("/Simulation.*", "", script_dir)
  } else {
    # Fallback: 假设脚本就在 Simulation/1 下，回退两级
    root_dir <- dirname(dirname(script_dir))
  }
  
  # 3. 定义 func 目录
  func_dir <- file.path(root_dir, "func")
  if (!dir.exists(func_dir)) warning(paste("Func dir not found at:", func_dir))
  
  # 4. 定义 res 输出目录 (.../WAIC_gated/res/{eid})
  res_dir <- file.path(root_dir, "res", eid)
  if (!dir.exists(res_dir)) {
    message(sprintf("[INIT] Creating output directory: %s", res_dir))
    dir.create(res_dir, recursive = TRUE)
  }
  
  return(list(root = root_dir, func = func_dir, res = res_dir))
}

# --- 执行路径设置 ---
current_file <- get_current_file()
paths <- get_project_paths(current_file, exp_id)

message(sprintf("[PATH] Project Root: %s", paths$root))
message(sprintf("[PATH] Func Dir: %s", paths$func))
message(sprintf("[PATH] Output Dir: %s", paths$res))

# --- Source 辅助函数 ---
# 直接使用绝对路径 source
source(file.path(paths$func, "ZM_weight.R"))
source(file.path(paths$func, "R_KL.R"))
source(file.path(paths$func, "EB_rMAP_func.R"))
source(file.path(paths$func, "PIP_functions.R"))
source(file.path(paths$func, "Gated_function_binary.R"))
source(file.path(paths$func, "TAP_function.R"))


# ==============================================================================
# 3. 核心模拟函数 (Run Single Trial)
# ==============================================================================
run_single_trial_extended <- function(seed_val, theta_c, theta_t, n, n.t, x.h, n.h, 
                                      if.prior, nf.prior, weight_eb1, 
                                      cutoff_1, method.w, prior.odds, delta3) {
  
  set.seed(seed_val)
  
  # Truth
  true_effect <- theta_t - theta_c
  
  # Generate Data
  x <- rbinom(1, size = n, prob = theta_c)
  x.T <- rbinom(1, size = n.t, prob = theta_t)
  
  # --- 0. Calculate Gated Decision ---
  gated_res <- Gated_decision(x, n, x.h, n.h)
  is_borrow <- gated_res$borrow 
  
  # --- Define Method Containers ---
  methods_res <- list()
  
  # 1. NP
  post_NP_c <- postmix(nf.prior, n = n, r = x)
  post_NP_t <- postmix(nf.prior, n = n.t, r = x.T)
  methods_res[["NP"]] <- list(post = post_NP_c, w = 0, decision = NA)
  
  # 2. SAM & Gated_SAM
  wSAM <- SAM_weight(if.prior, theta.h = theta_h, method.w = method.w, 
                     prior.odds = prior.odds, delta = delta3, n = n, r = x)
  prior_SAM <- SAM_prior(if.prior, nf.prior, weight = wSAM, delta = delta3)
  methods_res[["SAM"]] <- list(post = postmix(prior_SAM, n=n, r=x), w = wSAM, decision = NA)
  
  wSAM_gated <- ifelse(is_borrow, wSAM, 0)
  prior_Gated_SAM <- SAM_prior(if.prior, nf.prior, weight = wSAM_gated, delta = delta3)
  methods_res[["Gated_SAM"]] <- list(post = postmix(prior_Gated_SAM, n=n, r=x), w = wSAM_gated, decision = is_borrow)
  
  # 3. EB & Gated_EB
  cur_eb1_weight <- 1 - weight_eb1[x + 1] 
  prior_EB <- robustify(priormix = if.prior, weight = 1 - cur_eb1_weight, mean = 1/2)
  methods_res[["EB"]] <- list(post = postmix(prior_EB, n=n, r=x), w = cur_eb1_weight, decision = NA)
  
  wEB_gated <- ifelse(is_borrow, cur_eb1_weight, 0)
  prior_Gated_EB <- robustify(priormix = if.prior, weight = 1 - wEB_gated, mean = 1/2)
  methods_res[["Gated_EB"]] <- list(post = postmix(prior_Gated_EB, n=n, r=x), w = wEB_gated, decision = is_borrow)
  
  # 4. Mix50 & Gated_Mix50
  wMix50 <- 0.5
  prior_Mix50 <- robustify(if.prior, weight = 1 - wMix50, mean = 1/2)
  methods_res[["Mix50"]] <- list(post = postmix(prior_Mix50, n=n, r=x), w = wMix50, decision = NA)
  
  wMix50_gated <- ifelse(is_borrow, wMix50, 0)
  prior_Gated_Mix50 <- robustify(if.prior, weight = 1 - wMix50_gated, mean = 1/2)
  methods_res[["Gated_Mix50"]] <- list(post = postmix(prior_Gated_Mix50, n=n, r=x), w = wMix50_gated, decision = is_borrow)
  
  # 5. PIP & Gated_PIP
  pip_res <- PIP_method_binary(x, n, x.h, n.h, threshold = 0.05)
  wPIP <- pip_res$psi 
  methods_res[["PIP"]] <- list(post = pip_res$posterior, w = 1 - wPIP, decision = NA)
  
  psi_gated <- ifelse(is_borrow, wPIP, 1) 
  alpha_weak <- 1; beta_weak <- 1
  alpha_inf <- 1 + x.h; beta_inf <- 1 + n.h - x.h
  prior_Gated_PIP <- mixbeta(c(psi_gated, alpha_weak, beta_weak), c(1 - psi_gated, alpha_inf, beta_inf))
  methods_res[["Gated_PIP"]] <- list(post = postmix(prior_Gated_PIP, n=n, r=x), w = ifelse(is_borrow, 1 - wPIP, 0), decision = is_borrow)
  
  # 6. Gated (Original)
  methods_res[["Gated"]] <- list(post = gated_res$posterior, w = ifelse(is_borrow, 1, 0), decision = is_borrow)
  
  # 7. TAP
  tap_res <- TestAndPool_binary(x, n, x.h, n.h, alpha = 0.05)
  methods_res[["TAP"]] <- list(post = tap_res$posterior, w = ifelse(tap_res$borrow, 1, 0), decision = tap_res$borrow)
  
  
  # --- Calculate Metrics Loop ---
  # --- Calculate Metrics Loop ---
  interval_alpha <- 0.05
  interval_probs <- c(interval_alpha / 2, 1 - interval_alpha / 2)
  compute_interval_score <- function(lower, upper, truth, alpha = interval_alpha) {
    (upper - lower) +
      (2 / alpha) * (lower - truth) * as.numeric(truth < lower) +
      (2 / alpha) * (truth - upper) * as.numeric(truth > upper)
  }
  results_rows <- lapply(names(methods_res), function(m_name) {
    res <- methods_res[[m_name]]
    post_c <- res$post
    
    # Estimation (Theta C)
    theta_c_est <- summary(post_c)['mean']
    bias_theta_c <- theta_c_est - theta_c
    sq_err_theta_c <- bias_theta_c^2 
    
    # Treatment Effect Sampling
    samp_size <- 50000
    s_c <- rmix(post_c, samp_size)
    s_t <- rmix(post_NP_t, samp_size) 
    s_diff <- s_t - s_c
    
    effect_est <- mean(s_diff)
    effect_bias <- effect_est - true_effect
    effect_sq_err <- effect_bias^2 
    
    # ==========================================================
    # [新增] 1. Estimation of Theta_c 的 CI, Coverage 和 Interval Score
    # ==========================================================
    ci_c <- quantile(s_c, probs = interval_probs)
    L_c <- as.numeric(ci_c[1])
    U_c <- as.numeric(ci_c[2])
    
    # 覆盖率 (Coverage of Theta_c)
    is_covered_c <- (theta_c >= L_c & theta_c <= U_c)
    
    # 区间得分 (Interval Score of Theta_c)
    interval_score_c <- compute_interval_score(L_c, U_c, theta_c)
    
    # ==========================================================
    # [修改] 2. Treatment Effect 的 CI Bounds 和 Coverage
    # ==========================================================
    ci_effect <- quantile(s_diff, probs = interval_probs)
    L_effect <- as.numeric(ci_effect[1])
    U_effect <- as.numeric(ci_effect[2])
    
    # 覆盖率 (Coverage of Treatment Effect)
    is_covered_effect <- (true_effect >= L_effect & true_effect <= U_effect)
    
    # Power / Type I Error (Reject Null)
    prob_sup <- mean(s_diff > 0)
    is_rejected <- (prob_sup > 0.95) 
    
    # ==========================================================
    # 3. 汇总输出的 DataFrame
    # ==========================================================
    data.frame(
      seed = seed_val,
      method = m_name,
      Gated_decision = ifelse(is.null(res$decision), NA, as.integer(res$decision)),
      w = ifelse(is.null(res$w), NA, res$w),
      
      # Theta_c 的点估计指标
      theta_c_est = theta_c_est,
      bias_theta_c = bias_theta_c,
      sq_err_theta_c = sq_err_theta_c,
      
      # [新增] Theta_c 的区间估计指标
      theta_c_L = L_c,
      theta_c_U = U_c,
      is_covered_c = as.integer(is_covered_c),
      interval_score_c = interval_score_c,
      
      # Treatment Effect 的点估计指标
      effect_est = effect_est,
      effect_bias = effect_bias,
      effect_sq_err = effect_sq_err,
      
      # [修改] Treatment Effect 的区间估计指标
      effect_L = L_effect,
      effect_U = U_effect,
      is_covered_effect = as.integer(is_covered_effect),
      
      # 决策指标
      prob_sup = prob_sup,
      is_rejected = as.integer(is_rejected)
    )
  })
  return(do.call(rbind, results_rows))
}


# ==============================================================================
# 4. 主执行流程 (Main Execution)
# ==============================================================================

# --- A. 准备历史数据 (Once) ---
# 使用传入的 seed_val 初始化历史数据生成，保证可重复性
set.seed(seed_val) 

if (random_hist_data) {
  x.h <- rbinom(1, size = n_h, prob = theta_h)
} else {
  x.h <- round(theta_h * n_h)
}

message(sprintf("[HIST] x.h generated: %d (from n_h=%d, theta_h=%.2f)", x.h, n_h, theta_h))

if.prior <- mixbeta(c(1, 1 + x.h, 1 + n_h - x.h))

# Pre-calculate EB weights
obj_eb1 <- EB_rMAP(if.prior, nf.prior, ppp_cut = cutoff_1, n = n)
weight_eb1 <- obj_eb1$wdt$w_eb


# --- B. 运行模拟循环 ---
all_res_list <- vector("list", ntrial)

# 为每次试验生成独立的种子序列，避免并行时的种子冲突
# 使用 seed_val 作为基数
trial_seeds <- 1:ntrial + seed_val * 100 

message("Starting Simulation Loop...")

# 如果不想显示进度条刷屏，可以注释掉 cat
for (i in 1:ntrial) {
  if (i %% 500 == 0) cat(paste0(i, "/", ntrial, "... "))
  
  all_res_list[[i]] <- run_single_trial_extended(
    seed_val = trial_seeds[i],
    theta_c = theta_c, 
    theta_t = theta_t,
    n = n, n.t = n.t, x.h = x.h, n.h = n_h,
    if.prior = if.prior, nf.prior = nf.prior, weight_eb1 = weight_eb1,
    cutoff_1 = cutoff_1, method.w = method.w, prior.odds = prior.odds, delta3 = delta3
  )
}
cat("\nSimulation Finished.\n")


# --- C. 后处理 (Post-Processing - Base R) ---
final_df <- do.call(rbind, all_res_list)

# Join NP Reference for Ratios
np_indices <- which(final_df$method == "NP")
np_data <- final_df[np_indices, c("seed", "sq_err_theta_c", "effect_sq_err")]
colnames(np_data) <- c("seed", "np_sq_err_c", "np_sq_err_effect")

final_df <- merge(final_df, np_data, by = "seed", all.x = TRUE)

# Calculate Ratios
final_df$ratio_sq_err_c <- final_df$sq_err_theta_c / final_df$np_sq_err_c
final_df$ratio_sq_err_effect <- final_df$effect_sq_err / final_df$np_sq_err_effect


# --- D. 保存结果 ---
theta_folder_name <- paste0(theta_c, "_", theta_t)

n_folder_name <- paste0("nt=", n.t, "_n=", n, "_nh=", n_h, "_thetah=", theta_h)
method_list <- unique(final_df$method)

message(paste("Saving results to:", paths$res))

for (m in method_list) {
  # 构造路径: .../res/{eid}/{method}/{theta_c}_{theta_t}/
  method_dir <- file.path(paths$res, n_folder_name, m, theta_folder_name)
  
  if (!dir.exists(method_dir)) {
    dir.create(method_dir, recursive = TRUE)
  }
  
  subset_df <- final_df[final_df$method == m, ]
  write.csv(subset_df, file.path(method_dir, "result.csv"), row.names = FALSE)
}

message("All Done.")