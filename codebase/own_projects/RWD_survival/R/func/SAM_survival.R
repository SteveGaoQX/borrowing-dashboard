# Numerical repairs (2026-11-29): log-scale SAM LRT, exact zero mixture weights,
# and log-hazard sampling/comparison. Model, priors, cutoff and existing public
# arguments are unchanged. See codebase/methods/A8c_sam/code/SOURCE.md and runs/1.
postmix.gamma_self <- function(prior.mix, data.obs){
  # ———————— 0. 如果传进来的是纯非信息向量 length=3，就先包装成 list ————————
  if (is.numeric(prior.mix) && length(prior.mix) == 3) {
    # 约定：prior.mix = c(w0, a0, b0)
    w0 <- prior.mix[1]
    a0 <- prior.mix[2]
    b0 <- prior.mix[3]
    prior.mix <- list(
      w        = 0,          # 没有历史成分
      a        = a0,         # 把非信息当作“历史” comp1
      b        = b0,
      nf.prior = c(w0 = w0, a0 = a0, b0 = b0)
    )
  }
  
  # ———————— 1. 如果传进来的是那个矩阵，就拆成 list ————————
  else if (is.matrix(prior.mix) &&
           all(c("comp1","nf.prior") %in% colnames(prior.mix)) &&
           all(c("w","a","b")       %in% rownames(prior.mix)))
  {
    m <- prior.mix
    prior.mix <- list(
      w        = m["w",        "comp1"],
      a        = m["a",        "comp1"],
      b        = m["b",        "comp1"],
      nf.prior = c(
        w0 = m["w",        "nf.prior"],
        a0 = m["a",        "nf.prior"],
        b0 = m["b",        "nf.prior"]
      )
    )
  }
  
  # ———————— 2. 提取参数 ————————
  w   <- prior.mix$w
  a_h <- prior.mix$a
  b_h <- prior.mix$b
  a0  <- prior.mix$nf.prior["a0"]
  b0  <- prior.mix$nf.prior["b0"]
  
  r <- data.obs[1]  # 事件数
  Q <- data.obs[2]  # 暴露时间总和
  
  # posterior Gamma 的参数
  a1p <- a_h + r
  b1p <- b_h + Q
  a0p <- a0  + r
  b0p <- b0  + Q
  
  log_z1 <-  a_h * log(b_h) -
    (a_h + r) * log(b_h + Q) +
    lgamma(a_h + r) - lgamma(a_h)
  
  log_z0 <-  a0 * log(b0) -
    (a0 + r) * log(b0 + Q) +
    lgamma(a0 + r) - lgamma(a0)
  
  
  
  log_wz1 <- log(w) + log_z1
  log_wz0 <- log1p(-w) + log_z0
  mx       <- max(log_wz1, log_wz0)
  
  # 这里 exp(log_wz1 - mx) 和 exp(log_wz0 - mx) 肯定不会同时溢出到 0
  wz1      <- exp(log_wz1 - mx)
  wz0      <- exp(log_wz0 - mx)
  
  w.post   <- wz1 / (wz1 + wz0)
  
  
  
  # w.post   <- w*exp(log_z1) / (w*exp(log_z1) + (1-w)*exp(log_z0))
  
  # ———————— 5. 拼回输出矩阵 ————————
  mat <- rbind(
    w = c(comp1    = w.post,
          nf.prior = 1-w.post),
    a = c(comp1    = a1p,
          nf.prior = a0p),
    b = c(comp1    = b1p,
          nf.prior = b0p)
  )
  colnames(mat) <- c("posterior.comp1","posterior.comp0")
  class(mat) <- c("Univariate Gamma mixture", class(mat))
  mat
}
# ———————— 1. 从混合 Gamma 后验中采样 ————————
sample_posterior_log <- function(post_mix_mat, n = 10000) {
  if (!is.matrix(post_mix_mat) || nrow(post_mix_mat) < 3 || ncol(post_mix_mat) < 2) {
    stop("Input must be a matrix with at least 3 rows (w,a,b) and 2 columns.")
  }
  # rownames 必须至少包含 w, a, b
  if (!all(c("w","a","b") %in% rownames(post_mix_mat))) {
    stop("Matrix must have rownames 'w','a','b'")
  }
  
  # 第1列当 comp1，第2列当 nf.prior
  wpost  <- post_mix_mat["w", 1]
  shape1 <- post_mix_mat["a", 1]
  rate1  <- post_mix_mat["b", 1]
  shape0 <- post_mix_mat["a", 2]
  rate0  <- post_mix_mat["b", 2]
  
  # 抽组件指标：1→历史成分，0→非信息成分
  comp <- rbinom(n, size = 1, prob = wpost)
  out  <- numeric(n)
  n1   <- sum(comp == 1)
  n0   <- n - n1
  
  # Gamma(a) = Gamma(a+1) * U^(1/a) for a < 1. Keeping the draws on
  # the log scale prevents tiny hazards becoming artificial zero-valued ties.
  log_rgamma <- function(n, shape, rate) {
    if (shape < 1)
      log(rgamma(n, shape = shape + 1)) + log(runif(n)) / shape - log(rate)
    else log(rgamma(n, shape = shape, rate = rate))
  }
  if (n1 > 0) out[comp == 1] <- log_rgamma(n1, shape1, rate1)
  if (n0 > 0) out[comp == 0] <- log_rgamma(n0, shape0, rate0)
  
  out
}

# Preserve the original numeric-draw API for callers that need hazard samples.
sample_posterior <- function(post_mix_mat, n = 10000) {
  exp(sample_posterior_log(post_mix_mat, n))
}

# --- 必须先加载 required SAM functions: mixgamma, SAM_weight, SAM_prior, postmix.gamma_self, sample_posterior ---

SAM_survival <- function(data, delta = 0.2, a0_nf = 1, b0_nf = 0.001, c0_nf = 0.001) {
  # Subset data
  history_df   <- data[data$E == 1, ]
  control_df   <- data[data$C == 1, ]
  treatment_df <- data[data$Z == 1, ]
  
  # Historical data summary
  U_his     <- sum(history_df$time)
  delta_his <- sum(history_df$event)
  
  # Step 1: Construct informative prior from historical data
  prior.historical <- mixgamma(
    c(1, delta_his, U_his),
    param      = "ab",
    likelihood = "exp"
  )
  
  # Step 2: Control group observed data
  data.control <- rbind(
    sum(control_df$event),
    sum(control_df$time)
  )
  
  # Step 3: Compute SAM weight
  # Same LRT as SAM_weight.gammaMix, using log likelihood ratios to avoid 0/0.
  theta_h <- delta_his / U_his
  log_ratio <- function(shift) {
    if (theta_h + shift < 0) return(-Inf)
    if (theta_h + shift == 0)
      return(if (data.control[1] == 0) data.control[2] * theta_h else -Inf)
    data.control[1] * log1p(shift / theta_h) - data.control[2] * shift
  }
  wSAM <- plogis(-max(log_ratio(delta), log_ratio(-delta)))
  
  # Step 4: Construct SAM prior
  SAM.prior <- SAM_prior(
    if.prior = prior.historical,
    weight   = wSAM
  )
  
  # Step 5: Treatment group data
  data.trt <- rbind(
    sum(treatment_df$event),
    sum(treatment_df$time)
  )
  
  # Step 6: Non-informative prior
  nf.prior <- c(a0_nf, b0_nf, c0_nf)
  
  # Step 7: Posterior inference
  post_SAM      <- postmix.gamma_self(SAM.prior,   data = data.control)
  post_theta_t  <- postmix.gamma_self(nf.prior,    data = data.trt)
  
  # Step 8: Posterior sampling
  sam_lambda_samples  <- sample_posterior_log(post_SAM)
  trt_lambda_samples  <- sample_posterior_log(post_theta_t)
  
  # Step 9: Prob(lambda_trt < lambda_control)
  prob_gt_zero <- mean(trt_lambda_samples < sam_lambda_samples)
  
  # Step 10: Decision rule
  decision <- as.integer(prob_gt_zero > 0.95)
  
  # Return
  list(
    prob_gt_zero = prob_gt_zero,
    decision     = decision,
    wSAM         = wSAM,
    post_SAM     = post_SAM,
    post_theta_t = post_theta_t
  )
}
