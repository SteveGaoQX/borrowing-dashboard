

library(here)
library(dplyr)
library(utils)
source(here("R", "func","generation_func", "compute_true_ps_func.R"))
source(here("R", "func","general_helper", "helper.R"))


draw_exp <- function(rate, p_cens, censor = TRUE){
  t_ev <- rexp(length(rate), rate)
  if (!censor) return(list(time = t_ev, event = rep(1L, length(rate))))
  rate_c <- rate * p_cens/(1 - p_cens)
  t_ce   <- rexp(length(rate), rate_c)
  list(time  = pmin(t_ev, t_ce),
       event = as.integer(t_ev <= t_ce))
}

draw_piecewise <- function(rates_mat, cutpts, p_cens, censor = TRUE, seed = NULL){
  if (!is.null(seed)) set.seed(seed)
  stopifnot(is.matrix(rates_mat))
  J <- length(cutpts) - 1L
  stopifnot(J == ncol(rates_mat))
  n <- nrow(rates_mat)
  tmax <- max(cutpts)
  
  times  <- numeric(n)
  events <- integer(n)
  
  if (!censor) {
    for (i in seq_len(n)) {
      t_ev <- gen_piecewise_exp(cutpts, rates_mat[i, ], 1)
      # 超出随访上限 → 行政删失
      times[i]  <- min(t_ev, tmax)
      events[i] <- as.integer(t_ev <= tmax)  # 1=事件, 0=删失
    }
    return(list(time = times, event = events))
  }
  
  # 逐段删失率：mu_j = (p/(1-p)) * lambda_j
  k <- p_cens / (1 - p_cens)
  rate_c_mat <- k * rates_mat
  
  for (i in seq_len(n)) {
    t_ev <- gen_piecewise_exp(cutpts, rates_mat[i, ], 1)
    t_ce <- gen_piecewise_exp(cutpts, rate_c_mat[i, ], 1)
    
    # 观测时间与结局
    t_obs <- min(t_ev, t_ce, tmax)
    times[i]  <- t_obs
    events[i] <- as.integer(t_ev <= t_ce && t_ev <= tmax)  # 1=事件, 0=删失(原因性或行政)
  }
  
  list(time = times, event = events)
}




sim_data <- function(seed,
                     # --- 基础设置 ---
                     nt = 200, nc = 200, ne = 400,
                     cutpts = c(0, 6, 200),
                     truth_tau = 12,
                     
                     # --- 场景开关 ---
                     treat = FALSE,          
                     PH = FALSE,             
                     censor = FALSE, p_cens = 0.2,
                     calc_truth = TRUE, n_mc_truth = 1E4,
                     
                     # --- 协变量参数 ---
                     cov_params = list(
                       mu_x = 0, sigma_x = 0.5
                     ), # 用户可只传部分，我们在内部合并默认值
                     
                     # --- 模型系数参数 ---
                     model_params = list(
                       ph_beta0 = -1.6, ph_beta1 = 0.1, ph_alpha = 0.3,
                       nph_beta0 = c(-1.6, -2.4), nph_beta1 = 0.4, nph_alpha = c(0.5, -0.5)
                     ),
                     
                     # --- Shift & Confounding ---
                     # x_shift_mag: 正数向右偏，负数向左偏
                     x_shift = FALSE, x_shift_mag = 1.0, x_shift_prop = 1.0,
                     # y_shift_mag: 正数代表 Hazard 降低(生存更好)，负数代表 Hazard 升高(生存更差)
                     y_shift = FALSE, y_shift_mag = 0.2, y_shift_prop = 1.0,
                     unmeasured_conf = FALSE, u_scale = 0.5
) {
  
  set.seed(seed)
  
  # =================================================================
  # 0. 参数合并逻辑 (防止用户只传部分 list 导致默认值丢失)
  # =================================================================
  
  # 默认 Cov Params
  default_cov <- list(mu_x = 0, sigma_x = 0.5)
  cov_params <- modifyList(default_cov, as.list(cov_params))
  
  # 默认 Model Params
  default_model <- list(
    ph_beta0 = -1.6, ph_beta1 = 0.1, ph_alpha = 0.3,
    nph_beta0 = c(-1.6, -2.4), nph_beta1 = 0.4, nph_alpha = c(0.5, -0.5)
  )
  model_params <- modifyList(default_model, as.list(model_params))
  
  # 解包常用参数
  mu_trial_x <- cov_params$mu_x
  sigma_x    <- cov_params$sigma_x
  p_cens     <- 0.9 * p_cens
  K <- if (PH) 1 else (length(cutpts) - 1)
  
  # =================================================================
  # 1. 构造参数向量
  # =================================================================
  
  # Y Shift (xi)
  xi_val <- if (y_shift) y_shift_mag else 0
  xi_vec <- rep_len(xi_val, K)
  
  # U (Confounder)
  beta_u_ext_val   <- if (unmeasured_conf) u_scale else 0
  beta_u_ext_vec   <- rep_len(beta_u_ext_val, K)
  beta_u_trial_vec <- rep_len(0, K)
  
  # Core Parameters
  if (PH) {
    beta0_vec <- rep_len(model_params$ph_beta0, K)
    beta1_vec <- rep_len(model_params$ph_beta1, K)
    # Treat Effect: H1 use alpha, H0 use 0
    alpha_val <- if (treat) model_params$ph_alpha else 0
    alpha_vec <- rep_len(alpha_val, K)
  } else {
    beta0_vec <- rep_len(model_params$nph_beta0, K)
    beta1_vec <- rep_len(model_params$nph_beta1, K)
    # Treat Effect: H1 use alpha, H0 use 0
    raw_alpha <- if (treat) model_params$nph_alpha else 0
    alpha_vec <- rep_len(raw_alpha, K)
  }
  
  # =================================================================
  # 2. 生成观测数据 (Observed Data)
  # =================================================================
  
  # 3.1 U
  U_e <- runif(ne, 0, 1); U_c <- runif(nc, 0, 1); U_t <- runif(nt, 0, 1)
  
  # 3.2 External X (支持双向 Shift)
  if (x_shift) {
    n_shifted_x <- round(ne * x_shift_prop)
    n_normal_x  <- ne - n_shifted_x
    comp_id_x   <- sample(c(rep(1, n_shifted_x), rep(0, n_normal_x)))
    # + x_shift_mag (正负皆可)
    mu_vec_e    <- ifelse(comp_id_x == 1, mu_trial_x + x_shift_mag, mu_trial_x)
  } else {
    mu_vec_e <- rep(mu_trial_x, ne)
  }
  X_e <- rnorm(ne, mean = mu_vec_e, sd = sigma_x)
  
  # 3.3 Trial X
  X_c <- rnorm(nc, mu_trial_x, sigma_x)
  X_t <- rnorm(nt, mu_trial_x, sigma_x)
  
  # 3.4 Y Shift Indicator (支持双向 Shift)
  if (y_shift) {
    n_shifted_y <- round(ne * y_shift_prop)
    n_normal_y  <- ne - n_shifted_y
    Egen_e <- sample(c(rep(1, n_shifted_y), rep(0, n_normal_y)))
  } else {
    Egen_e <- rep(0, ne)
  }
  Egen_c <- rep(0, nc); Egen_t <- rep(0, nt)
  
  # Indicators
  Z_e <- rep(0, ne); E_e <- rep(1, ne); C_e <- rep(0, ne) 
  Z_c <- rep(0, nc); E_c <- rep(0, nc); C_c <- rep(1, nc)
  Z_t <- rep(1, nt); E_t <- rep(0, nt); C_t <- rep(0, nt)
  
  # =================================================================
  # 3. 生成生存时间
  # =================================================================
  
  if (PH) {
    # 标量计算
    calc_rate_ph <- function(X, U, Z, Egen, bu) {
      exp(beta0_vec[1] - beta1_vec[1]*X - bu*U - alpha_vec[1]*Z - xi_vec[1]*Egen)
    }
    rate_e <- calc_rate_ph(X_e, U_e, Z_e, Egen_e, beta_u_ext_val)
    rate_c <- calc_rate_ph(X_c, U_c, Z_c, Egen_c, 0)
    rate_t <- calc_rate_ph(X_t, U_t, Z_t, Egen_t, 0)
    
    ext <- draw_exp(rate_e, p_cens, censor)
    ctr <- draw_exp(rate_c, p_cens, censor)
    trt <- draw_exp(rate_t, p_cens, censor)
    
  } else {
    # 矩阵计算 (Piecewise)
    mk_rate_mat <- function(X, Z, U, Egen, bu_vec){
      n <- length(X)
      # tcrossprod (n x 1) * (1 x K) -> n x K matrix
      eta <- tcrossprod(rep(1, n), beta0_vec) -
        tcrossprod(X,         beta1_vec) -
        tcrossprod(U,         bu_vec) - 
        tcrossprod(Z,         alpha_vec)  -
        tcrossprod(Egen,      xi_vec)    
      exp(eta) 
    }
    
    rate_e_mat <- mk_rate_mat(X_e, Z_e, U_e, Egen_e, beta_u_ext_vec)
    rate_c_mat <- mk_rate_mat(X_c, Z_c, U_c, Egen_c, beta_u_trial_vec)
    rate_t_mat <- mk_rate_mat(X_t, Z_t, U_t, Egen_t, beta_u_trial_vec)
    
    ext <- draw_piecewise(rate_e_mat, cutpts, p_cens, censor)
    ctr <- draw_piecewise(rate_c_mat, cutpts, p_cens, censor)
    trt <- draw_piecewise(rate_t_mat, cutpts, p_cens, censor)
  }
  
  # =================================================================
  # 4. 组合 Data Frame
  # =================================================================
  # 标记是否发生了 Shift (用于后续诊断)
  x_status_e <- if(x_shift) (comp_id_x == 1) else rep(FALSE, ne)
  y_status_e <- if(y_shift) (Egen_e == 1) else rep(FALSE, ne)
  
  df_e <- data.frame(time = ext$time, event = ext$event, w = 1, Group = "External", 
                     X = X_e, U = U_e, Z = Z_e, E = E_e, C = C_e, E_i_gen = Egen_e,
                     is_x_shifted = x_status_e, is_y_shifted = y_status_e)
  
  df_c <- data.frame(time = ctr$time, event = ctr$event,w = 1, Group = "Control",
                     X = X_c, U = U_c, Z = Z_c, E = E_c, C = C_c, E_i_gen = Egen_c,
                     is_x_shifted = FALSE, is_y_shifted = FALSE)
  
  df_t <- data.frame(time = trt$time, event = trt$event,w = 1, Group = "Treatment",
                     X = X_t, U = U_t, Z = Z_t, E = E_t, C = C_t, E_i_gen = Egen_t,
                     is_x_shifted = FALSE, is_y_shifted = FALSE)
  
  dat <- rbind(df_t, df_c, df_e)
  rownames(dat) <- NULL
  
  # =================================================================
  # 5. Truth Calculation
  # =================================================================
  true_effect_val <- NA; rmst_t_val <- NA; rmst_c_val <- NA
  
  if (calc_truth) {
    # Target Population: 
    # 1. Trial X Distribution
    # 2. No U effect (beta_u=0)
    # 3. No Y-shift (Egen=0)
    X_mc <- rnorm(n_mc_truth, mean = mu_trial_x, sd = sigma_x)
    
    calc_mc_rmst_vec <- function(Z_val) {
      rmst_sum <- numeric(n_mc_truth)
      surv_prob <- rep(1, n_mc_truth)
      
      for (k in 1:K) {
        t_start <- if (PH) 0 else cutpts[k]
        t_end   <- if (PH) truth_tau else cutpts[k+1]
        
        # Hazard Calculation for Truth:
        # beta_u=0, Egen=0
        eta <- beta0_vec[k] - beta1_vec[k]*X_mc - 0 - alpha_vec[k]*Z_val - 0
        lambda_k <- exp(eta)
        
        eff_start <- pmin(t_start, truth_tau)
        eff_end   <- pmin(t_end, truth_tau)
        delta_t   <- pmax(0, eff_end - eff_start)
        
        # Area calculation (Robust to lambda -> 0)
        # S(t_start) * integral_0^dt exp(-lambda*u) du
        term <- ifelse(abs(lambda_k) < 1e-10, 
                       delta_t, 
                       (1 - exp(-lambda_k * delta_t)) / lambda_k)
        
        rmst_sum <- rmst_sum + surv_prob * term
        
        # Update S(t) to the end of the full interval
        full_delta <- t_end - t_start
        surv_prob <- surv_prob * exp(-lambda_k * full_delta)
        
        if (eff_end >= truth_tau) break 
      }
      return(mean(rmst_sum))
    }
    
    rmst_t_val <- calc_mc_rmst_vec(Z_val = 1)
    rmst_c_val <- calc_mc_rmst_vec(Z_val = 0)
    true_effect_val <- rmst_t_val - rmst_c_val
  }
  
  # =================================================================
  # 6. Return
  # =================================================================
  cens_rate_overall <- mean(dat$event == 0)
  
  pars_out <- list(
    model = if (PH) "PH" else "Piecewise",
    beta0 = beta0_vec, beta1 = beta1_vec, alpha = alpha_vec,
    params_input = model_params
  )
  
  list(data = dat,
       PH = PH,
       pars = pars_out,
       censoring_rate = cens_rate_overall,
       truth = list(
         tau = truth_tau,
         rmst_trt = rmst_t_val,
         rmst_ctrl = rmst_c_val,
         true_diff = true_effect_val
       ))
}






