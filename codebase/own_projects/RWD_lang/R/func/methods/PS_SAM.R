estimate_diff_bias_var <- function(post_SAM, post_theta_t, theta_diff_truth, n_sample = 5000) {
  # Sample from the posterior distributions
  sam_samples <- rmix(post_SAM, n_sample)
  theta_t_samples <- rmix(post_theta_t, n_sample)
  
  # Compute the sample differences
  diff_samples <- theta_t_samples - sam_samples
  
  # Estimate bias and variance
  est_bias <- mean(diff_samples) - theta_diff_truth
  est_var  <- var(diff_samples)
  
  return(list(
    bias = est_bias,
    variance = est_var
  ))
}
