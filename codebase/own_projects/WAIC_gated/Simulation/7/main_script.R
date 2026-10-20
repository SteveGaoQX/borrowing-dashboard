#!/usr/bin/env Rscript

# ==============================================================================
# 1. 参数解析 (Argument Parsing)
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)

if (length(args) > 0) {
  message("----------------------------------------------------------------")
  message("[DEBUG] Received Args:")
  print(args)
  message("----------------------------------------------------------------")
}

# 检查基础必需参数数量 (前 9 个)
if (length(args) < 9L) {
  stop(paste("Expected at least 9 args:",
             "seed, ntrial, n, n.t, n_h, mean_h, theta_c, theta_t, exp_id"))
}

# --- 必需参数 ---
seed_val <- as.integer(args[1])  # 随机种子
ntrial   <- as.integer(args[2])  # 模拟次数 (e.g., 2000)
n        <- as.integer(args[3])  # 当前 Control 样本量 (e.g., 300)
n.t      <- as.integer(args[4])  # 当前 Treatment 样本量 (e.g., 600)
n_h      <- as.integer(args[5])  # 历史样本量 (e.g., 600)
mean_h   <- as.numeric(args[6])  # 历史真实均值 (theta_h, e.g., 0)
theta_c  <- as.numeric(args[7])  # 当前 Control 真实均值
theta_t  <- as.numeric(args[8])  # 当前 Treatment 真实均值
exp_id   <- args[9]              # 实验ID

# --- 连续型特定参数 (带默认值) ---
mean_0           <- if (length(args) >= 10) as.numeric(args[10]) else 0
se_0             <- if (length(args) >= 11) as.numeric(args[11]) else 3
effect_size      <- if (length(args) >= 12) as.numeric(args[12]) else 0.15
sigma            <- if (length(args) >= 13) as.numeric(args[13]) else 1
#sigma here is used for 
# 1 first generate historical data
# 2 then generate concurrent control data
cur_sigma_h      <- if (length(args) >= 14) as.numeric(args[14]) else 0.03
cutoff_1         <- if (length(args) >= 15) as.numeric(args[15]) else 0.8
delta3           <- if (length(args) >= 16) as.numeric(args[16]) else sigma * effect_size
# --- [新增] Random Historical Data Switch ---
random_hist_data <- if (length(args) >= 17) as.logical(args[17]) else TRUE

# --- 内部固定参数 ---
method.w   <- 'LRT'
prior.odds <- 1
effect     <- theta_t - theta_c

message(sprintf("[CONFIG] Theta_C: %.3f | Theta_T: %.3f | Effect: %.3f", theta_c, theta_t, effect))
message(sprintf("[CONFIG] N: %d | N_T: %d | N_H: %d | Sigma: %.2f", n, n.t, n_h, sigma))

# ==============================================================================
# 2. 依赖加载与路径设置
# ==============================================================================
suppressPackageStartupMessages({
  library(RBesT)
  library(tidyverse)
  library(SAMprior)
  library(here)
})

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
  script_dir <- if (is.null(current_file)) getwd() else dirname(current_file)
  if (grepl("Simulation", script_dir)) {
    root_dir <- sub("/Simulation.*", "", script_dir)
  } else {
    root_dir <- dirname(dirname(script_dir))
  }
  func_dir <- file.path(root_dir, "func")
  res_dir <- file.path(root_dir, "res", eid)
  if (!dir.exists(res_dir)) dir.create(res_dir, recursive = TRUE)
  return(list(root = root_dir, func = func_dir, res = res_dir))
}

paths <- get_project_paths(get_current_file(), exp_id)

source(file.path(paths$func, "EB_rMAP_func.R"))
source(file.path(paths$func, "Gated_function_continuous.R"))
source(file.path(paths$func, "PIP_functions.R"))
source(file.path(paths$func, "TAP_function.R"))



# ==============================================================================
# 4. 核心模拟函数 (Run Single Trial)
# ==============================================================================
run_single_trial_continuous <- function(seed_val, theta_c, theta_t, n, n.t, 
                                        emp_mean_h, emp_sigma_h, mean_0, se_0, sigma, 
                                        if.prior, nf.prior, obj_eb, 
                                        method.w, prior.odds, delta3) {
  set.seed(seed_val)
  
  # Truth
  true_effect <- theta_t - theta_c
  
  # Generate Continuous Data
  cur_data.control <- rnorm(n, mean = theta_c, sd = sigma)
  cur_data.trt <- rnorm(n.t, mean = theta_t, sd = sigma)
  theta_c_hat <- mean(cur_data.control)
  
  # --- 0. Calculate Gated Decision ---
  gated_res <- Gated_decision_cont(cur_data.control, emp_mean_h, emp_sigma_h, mean_0, se_0, sigma)
  is_borrow <- gated_res$borrow
  
  # --- Define Method Containers ---
  methods_res <- list()
  
  # 1. NP (Non-informative)
  post_NP_c <- postmix(nf.prior, data = cur_data.control)
  post_NP_t <- postmix(nf.prior, data = cur_data.trt)
  methods_res[["NP"]] <- list(post = post_NP_c, w = 0, decision = NA)
  
  # 2. SAM & Gated_SAM
  # SAM 应该锚定 emp_mean_h
  wSAM <- SAM_weight(if.prior = if.prior, theta.h = emp_mean_h, method.w = method.w, 
                     prior.odds = prior.odds, delta = delta3, data = cur_data.control)
  prior_SAM <- SAM_prior(if.prior = if.prior, nf.prior = nf.prior, weight = wSAM, sigma = sigma)
  methods_res[["SAM"]] <- list(post = postmix(prior_SAM, data = cur_data.control), w = wSAM, decision = NA)
  
  wSAM_gated <- ifelse(is_borrow, wSAM, 0)
  prior_Gated_SAM <- SAM_prior(if.prior = if.prior, nf.prior = nf.prior, weight = wSAM_gated, sigma = sigma)
  methods_res[["Gated_SAM"]] <- list(post = postmix(prior_Gated_SAM, data = cur_data.control), w = wSAM_gated, decision = is_borrow)
  
  # 3. EB & Gated_EB
  cur_eb1_weight <- 1 - wEB_robust(obj_eb, theta_c_hat)
  prior_EB <- robustify(priormix = if.prior, weight = 1 - cur_eb1_weight, mean = summary(if.prior)[1], sigma = sigma)
  methods_res[["EB"]] <- list(post = postmix(prior_EB, data = cur_data.control), w = cur_eb1_weight, decision = NA)
  
  wEB_gated <- ifelse(is_borrow, cur_eb1_weight, 0)
  prior_Gated_EB <- robustify(priormix = if.prior, weight = 1 - wEB_gated, mean = summary(if.prior)[1], sigma = sigma)
  methods_res[["Gated_EB"]] <- list(post = postmix(prior_Gated_EB, data = cur_data.control), w = wEB_gated, decision = is_borrow)
  
  # 4. Mix50 & Gated_Mix50
  wMix50 <- 0.5
  prior_Mix50 <- robustify(priormix = if.prior, weight = 1 - wMix50, mean = summary(if.prior)[1], sigma = sigma)
  methods_res[["Mix50"]] <- list(post = postmix(prior_Mix50, data = cur_data.control), w = wMix50, decision = NA)
  
  wMix50_gated <- ifelse(is_borrow, wMix50, 0)
  prior_Gated_Mix50 <- robustify(priormix = if.prior, weight = 1 - wMix50_gated, mean = summary(if.prior)[1], sigma = sigma)
  methods_res[["Gated_Mix50"]] <- list(post = postmix(prior_Gated_Mix50, data = cur_data.control), w = wMix50_gated, decision = is_borrow)

  # 5. TAP (normal version)
  tap_res <- TestAndPool_normal(
    y_bar = theta_c_hat,
    n = n,
    sigma = sigma,
    mu_inf = emp_mean_h,
    tau_inf = emp_sigma_h,
    alpha = 0.05,
    mu_weak = mean_0,
    tau_weak = se_0
  )
  methods_res[["TAP"]] <- list(post = tap_res$posterior, w = ifelse(tap_res$borrow, 1, 0), decision = tap_res$borrow)

  # 6. PIP & Gated_PIP (normal version)
  pip_res <- PIP_method_normal(
    y_bar = theta_c_hat,
    n = n,
    sigma = sigma,
    mu_inf = emp_mean_h,
    tau_inf = emp_sigma_h,
    mu_weak = mean_0,
    tau_weak = se_0,
    threshold = 0.05
  )
  methods_res[["PIP"]] <- list(post = pip_res$posterior, w = 1 - pip_res$psi, decision = NA)

  psi_gated <- ifelse(is_borrow, pip_res$psi, 1)
  prior_Gated_PIP <- mixnorm(
    c(psi_gated, mean_0, se_0),
    c(1 - psi_gated, emp_mean_h, emp_sigma_h)
  )
  post_Gated_PIP <- postmix(prior_Gated_PIP, m = theta_c_hat, se = sigma / sqrt(n))
  methods_res[["Gated_PIP"]] <- list(post = post_Gated_PIP, w = ifelse(is_borrow, 1 - pip_res$psi, 0), decision = is_borrow)
  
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
# 5. 主执行流程 (Main Execution)
# ==============================================================================

# --- A. 准备历史数据与先验 (Once) ---
set.seed(seed_val)

if (random_hist_data) {
  # Generate historical data randomly
  hist_data <- rnorm(n_h, mean = mean_h, sd = sigma)
  emp_mean_h <- mean(hist_data)
  emp_sigma_h <- sd(hist_data) / sqrt(n_h) # Standard error of the mean
  message(sprintf("[HIST] Random historical data generated: Emp_Mean=%.4f, Emp_SE=%.4f", emp_mean_h, emp_sigma_h))
} else {
  # Use theoretical values
  emp_mean_h <- mean_h
  # FIX: historical prior SE must scale with n_h (deterministic analog of the
  # random branch's sd/sqrt(n_h)). Was hardcoded to cur_sigma_h=0.1, which is
  # only correct at n_h=900 (=3/sqrt(900)); n_h=100/3600 were wrong.
  emp_sigma_h <- sigma / sqrt(n_h)
  message(sprintf("[HIST] Fixed historical data used: Mean=%.4f, SE=%.4f", emp_mean_h, emp_sigma_h))
}

# Construct Priors using Empirical/Fixed values
if.prior <- mixnorm(c(1, emp_mean_h, emp_sigma_h))
nf.prior <- mixnorm(c(1, mean_0, se_0))

# 预计算 EB rMAP Object (Once per script)
step <- 0.1 
range_y <- c(-3*sigma, 3*sigma)
y_range_full <- seq(range_y[1], range_y[2], by = step)
break_num <- length(y_range_full)

obj_eb <- EB_rMAP(if.prior, nf.prior, ppp_cut = cutoff_1, n = n, y_range = range_y, nbreak = break_num)

# --- B. 运行模拟循环 ---
all_res_list <- vector("list", ntrial)
trial_seeds <- 1:ntrial + seed_val * 100 

message("Starting Simulation Loop...")

for (i in 1:ntrial) {
  if (i %% 500 == 0) cat(paste0(i, "/", ntrial, "... "))
  
  all_res_list[[i]] <- run_single_trial_continuous(
    seed_val = trial_seeds[i],
    theta_c = theta_c, theta_t = theta_t,
    n = n, n.t = n.t, 
    emp_mean_h = emp_mean_h, emp_sigma_h = emp_sigma_h, 
    mean_0 = mean_0, se_0 = se_0, sigma = sigma,
    if.prior = if.prior, nf.prior = nf.prior, obj_eb = obj_eb,
    method.w = method.w, prior.odds = prior.odds, delta3 = delta3
  )
}
cat("\nSimulation Finished.\n")

# --- C. 后处理 (Post-Processing) ---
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
# --- D. 保存结果 ---
theta_folder_name <- paste0(theta_c, "_", theta_t)

# 新增：生成带有 n 和 n_h 值的文件夹名称 (例如: "n=150_nh=300")
n_folder_name <- paste0("nt=", n.t, "_n=", n, "_nh=", n_h, "_d=", effect_size)# 如果你坚决不需要中间的下划线，可以改成：paste0("n=", n, "nh=", n_h)

method_list <- unique(final_df$method)

message(paste("Saving results to base dir:", paths$res))

for (m in method_list) {
  # 修改：将 n_folder_name 插入到 paths$res 和 m 之间
  method_dir <- file.path(paths$res, n_folder_name, m, theta_folder_name)
  
  if (!dir.exists(method_dir)) {
    dir.create(method_dir, recursive = TRUE)
  }
  
  subset_df <- final_df[final_df$method == m, ]
  
  write.csv(subset_df, file.path(method_dir, "result.csv"), row.names = FALSE)
}

message("All Done.")

