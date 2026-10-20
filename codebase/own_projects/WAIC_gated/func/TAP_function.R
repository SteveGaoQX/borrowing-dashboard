library(RBesT)

#' Test and Pool Decision Function
#' 
#' Uses Fisher's Exact Test to compare current and historical data.
#' If p-value > alpha, Pool (Borrow). Otherwise, Separate (No Borrow).
#' 
#' @param x Current trial events
#' @param n Current trial sample size
#' @param x.h Historical events
#' @param n.h Historical sample size
#' @param alpha Significance level (default 0.05 or 0.1)
#' @param a.prior Prior alpha (default 1)
#' @param b.prior Prior beta (default 1)
#' 
#' @return List containing decision, posterior object, and p-value
TestAndPool_binary <- function(x, n, x.h, n.h, alpha = 0.05, a.prior = 1, b.prior = 1) {
  
  # 1. 构建列联表 (Contingency Table) for Fisher Test
  # Rows: Event, No-Event
  # Cols: Current, Historical
  data_matrix <- matrix(c(x, n - x, x.h, n.h - x.h), nrow = 2)
  
  # 2. 执行检验 (Fisher's Exact Test is robust for small counts)
  # 如果计算速度是瓶颈且数值较大，可以用 prop.test (Chi-sq)
  test_res <- tryCatch({
    fisher.test(data_matrix)
  }, error = function(e) {
    list(p.value = 1) # Fallback if fails (rare)
  })
  
  p_val <- test_res$p.value
  
  # 3. 决策逻辑
  decision <- FALSE # Default to Separate
  post_obj <- NULL
  
  if (p_val > alpha) {
    # --- POOL (Consistency verified) ---
    decision <- TRUE
    # Posterior = Beta(alpha + x + xh, beta + n - x + nh - xh)
    new_a <- a.prior + x + x.h
    new_b <- b.prior + n - x + n.h - x.h
    post_obj <- mixbeta(c(1, new_a, new_b))
    
  } else {
    # --- SEPARATE (Conflict detected) ---
    decision <- FALSE
    # Posterior = Beta(alpha + x, beta + n - x)
    new_a <- a.prior + x
    new_b <- b.prior + n - x
    post_obj <- mixbeta(c(1, new_a, new_b))
  }
  
  return(list(
    borrow = decision,
    posterior = post_obj,
    p_value = p_val
  ))
}


library(RBesT)

#' Test and Pool Decision Function for Normal Data
#' 
#' Uses a Z-test (assuming known variance) to compare current and historical means.
#' If p-value > alpha, use Historical Prior (Pool). Otherwise, use Weak Prior (Separate).
#' 
#' @param y_bar Current sample mean
#' @param n Current sample size
#' @param sigma Current population standard deviation (known or estimated)
#' @param mu_inf Historical mean (mean of historical data)
#' @param tau_inf Historical standard error (sd of historical mean, i.e., sigma_h / sqrt(n_h))
#' @param alpha Significance level (default 0.05 or 0.1)
#' @param mu_weak Weak prior mean (default 0)
#' @param tau_weak Weak prior sd (default 100)
#' 
#' @return List containing decision, posterior object, and p-value
TestAndPool_normal <- function(y_bar, n, sigma, mu_inf, tau_inf, 
                               alpha = 0.05, mu_weak = 0, tau_weak = 100) {
  
  # 1. 计算检验统计量 (Z-test)
  # H0: mu_current = mu_historical
  # Z = (Mean_curr - Mean_hist) / sqrt(SE_curr^2 + SE_hist^2)
  
  se_curr <- sigma / sqrt(n)
  se_hist <- tau_inf
  
  se_diff <- sqrt(se_curr^2 + se_hist^2)
  z_stat <- (y_bar - mu_inf) / se_diff
  
  # Two-sided P-value
  p_val <- 2 * (1 - pnorm(abs(z_stat)))
  
  # 2. 决策逻辑
  decision <- FALSE # Default to Separate
  post_obj <- NULL
  prior_used <- NULL
  
  if (p_val > alpha) {
    # --- POOL (Borrowing) ---
    decision <- TRUE
    # Prior = Historical Informative Prior
    prior_used <- mixnorm(c(1, mu_inf, tau_inf))
    
  } else {
    # --- SEPARATE (No Borrowing) ---
    decision <- FALSE
    # Prior = Weak Prior
    prior_used <- mixnorm(c(1, mu_weak, tau_weak))
  }
  
  # 3. 更新后验 (Bayesian Update)
  # Posterior based on the selected prior and current data
  post_obj <- postmix(prior_used, m = y_bar, se = se_curr)
  
  return(list(
    borrow = decision,
    posterior = post_obj,
    p_value = p_val
  ))
}