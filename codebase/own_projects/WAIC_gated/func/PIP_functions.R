library(RBesT)

# 1. 核心计算 psi 的函数 (你提供的代码)
get_psi_binomial <- function(y_obs, n, alpha_inf, beta_inf, alpha_weak=1, beta_weak=1, threshold=0.05) {
  
  # psi 的搜索网格 (从 0 到 1)
  psi_grid <- seq(0, 1, by = 0.02)
  S <- 2000 # 模拟次数 (为了速度稍微调低，实际跑可以改回 10000)
  
  # 存储每个 psi 对应的 P-value
  p_values <- numeric(length(psi_grid))
  
  for (i in seq_along(psi_grid)) {
    psi <- psi_grid[i]
    
    # 1. 从混合先验中采样 theta
    component <- rbinom(S, 1, prob = psi) 
    theta_sample <- numeric(S)
    
    idx_weak <- component == 1
    theta_sample[idx_weak] <- rbeta(sum(idx_weak), alpha_weak, beta_weak)
    theta_sample[!idx_weak] <- rbeta(sum(!idx_weak), alpha_inf, beta_inf)
    
    # 2. 生成先验预测数据 (y_rep)
    y_rep <- rbinom(S, size = n, prob = theta_sample)
    
    # 3. 计算 P-value
    tab <- table(factor(y_rep, levels = 0:n)) / S
    prob_y_rep <- as.numeric(tab[y_rep + 1]) 
    prob_y_obs <- as.numeric(tab[y_obs + 1]) 
    
    if (prob_y_obs == 0) {
      p_values[i] <- 0
    } else {
      p_values[i] <- sum(prob_y_rep <= prob_y_obs) / S
    }
  }
  
  # 4. 找到满足 P-value >= threshold 的最小 psi
  valid_indices <- which(p_values >= threshold)
  
  if (length(valid_indices) == 0) {
    return(list(psi = 1, p_values = p_values)) 
  } else {
    best_psi <- psi_grid[min(valid_indices)]
    return(list(psi = best_psi, p_values = p_values, selected_p = p_values[min(valid_indices)]))
  }
}

# 2. PIP Method 封装接口
# 输入: 当前数据 x, n; 历史数据 x.h, n.h
# 输出: 混合权重 psi, 混合先验对象, 后验对象
PIP_method_binary <- function(x, n, x.h, n.h, threshold = 0.05) {
  
  # 定义历史先验 (Informative) 和 弱先验 (Weak) 的参数
  # 假设弱先验为 Beta(1,1)
  alpha_weak <- 1
  beta_weak <- 1
  
  # 历史先验参数 (Beta(1+xh, 1+nh-xh))
  alpha_inf <- 1 + x.h
  beta_inf <- 1 + n.h - x.h
  
  # 计算 psi
  psi_res <- get_psi_binomial(y_obs = x, n = n, 
                              alpha_inf = alpha_inf, beta_inf = beta_inf,
                              alpha_weak = alpha_weak, beta_weak = beta_weak,
                              threshold = threshold)
  psi <- psi_res$psi
  
  # 构建混合先验: psi * Weak + (1-psi) * Informative
  # RBesT 的 mixbeta 格式: (weight, alpha, beta)
  pip_prior <- mixbeta(
    c(psi, alpha_weak, beta_weak),
    c(1 - psi, alpha_inf, beta_inf)
  )
  
  # 计算后验
  pip_post <- postmix(pip_prior, n = n, r = x)
  
  return(list(
    psi = psi,
    prior = pip_prior,
    posterior = pip_post,
    p_value = psi_res$selected_p
  ))
}









#' 计算 Normal 数据的混合权重 psi (Helper Function)
#' @param y_bar 当前样本均值
#' @param n 当前样本量
#' @param sigma 数据标准差 (已知或估计值)
#' @param mu_inf 历史信息先验均值
#' @param tau_inf 历史信息先验标准差
#' @param mu_weak 弱先验均值
#' @param tau_weak 弱先验标准差
get_psi_normal <- function(y_bar, n, sigma, mu_inf, tau_inf, mu_weak, tau_weak, threshold=0.05) {
  
  psi_grid <- seq(0, 1, by = 0.01)
  S <- 2000 # 模拟次数
  p_values <- numeric(length(psi_grid))
  
  # 似然函数的标准误 (Standard Error of the Mean)
  sigma_likelihood <- sigma / sqrt(n)
  
  for (i in seq_along(psi_grid)) {
    psi <- psi_grid[i]
    
    # 1. 从混合先验采样 mu
    component <- rbinom(S, 1, prob = psi)
    mu_sample <- numeric(S)
    
    idx_weak <- component == 1
    mu_sample[idx_weak] <- rnorm(sum(idx_weak), mu_weak, tau_weak)
    mu_sample[!idx_weak] <- rnorm(sum(!idx_weak), mu_inf, tau_inf)
    
    # 2. 生成先验预测数据 (y_bar_rep)
    # y_bar_rep | mu ~ N(mu, sigma^2/n)
    y_rep <- rnorm(S, mean = mu_sample, sd = sigma_likelihood)
    
    # 3. 计算 P-value (基于核密度估计 Density Estimation)
    # 模拟论文中 M_T( m_T(t) <= m_T(t_0) ) 的逻辑
    d_rep <- density(y_rep, n = 1024) 
    
    # 插值获取密度高度
    f_rep <- approx(d_rep$x, d_rep$y, xout = y_rep)$y
    f_obs <- approx(d_rep$x, d_rep$y, xout = y_bar)$y
    
    if (is.na(f_obs)) f_obs <- 0 # 观测值极其偏离，密度近似为0
    
    p_values[i] <- mean(f_rep <= f_obs)
  }
  
  valid_indices <- which(p_values >= threshold)
  
  if (length(valid_indices) == 0) {
    return(list(psi = 1, p_values = p_values))
  } else {
    best_psi <- psi_grid[min(valid_indices)]
    return(list(psi = best_psi, p_values = p_values, selected_p = p_values[min(valid_indices)]))
  }
}

#' PIP Method for Normal Data (Main Wrapper)
#' @param y_bar 当前观测均值
#' @param n 当前样本量
#' @param sigma 数据标准差 (Population SD or estimated)
#' @param mu_inf 历史信息先验均值 (通常来自历史数据的 mean)
#' @param tau_inf 历史信息先验标准差 (通常来自历史数据的 SE)
#' @param mu_weak 弱先验均值 (默认 0)
#' @param tau_weak 弱先验标准差 (默认 100 * tau_inf)
#' @return List containing psi, prior (RBesT object), posterior (RBesT object)
PIP_method_normal <- function(y_bar, n, sigma, mu_inf, tau_inf, mu_weak=NULL, tau_weak=NULL, threshold=0.05) {
  
  # 设置弱先验默认值
  if(is.null(mu_weak)) mu_weak <- 0
  if(is.null(tau_weak)) tau_weak <- 100  # 或者设为非常大的数
  
  # 1. 计算最佳 psi
  psi_res <- get_psi_normal(y_bar = y_bar, n = n, sigma = sigma,
                            mu_inf = mu_inf, tau_inf = tau_inf,
                            mu_weak = mu_weak, tau_weak = tau_weak,
                            threshold = threshold)
  psi <- psi_res$psi
  
  # 2. 构建混合先验 (RBesT mixnorm)
  # mixnorm 格式: c(weight, mean, sd)
  # 注意: RBesT 的 mixnorm 定义的是 standard deviation，不是 variance 或 precision
  pip_prior <- mixnorm(
    c(psi, mu_weak, tau_weak),
    c(1 - psi, mu_inf, tau_inf)
  )
  
  # 3. 更新后验
  # 对于正态分布，postmix 需要: prior, m (sample mean), se (standard error of mean)
  # se = sigma / sqrt(n)
  se_obs <- sigma / sqrt(n)
  pip_post <- postmix(pip_prior, m = y_bar, se = se_obs)
  
  return(list(
    psi = psi,
    prior = pip_prior,
    posterior = pip_post,
    p_value = psi_res$selected_p,
    theta_est = summary(pip_post)['mean'] # 后验均值
  ))
}

