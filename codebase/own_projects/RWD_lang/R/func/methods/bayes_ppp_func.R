compute_post_param_gibbs <- function(Y_control, X_control,
                                     beta0 = NULL, Sigma0 = NULL,
                                     alpha0 = 1, delta0 = 1,
                                     iter_sampling = 2000, iter_warmup = 1000, thin = 5,
                                     seed) {
  
  set.seed(seed)
  
  X <- cbind(1, X_control)
  colnames(X) <- c("(Intercept)", colnames(X_control))
  covariate_names <- colnames(X)
  N <- nrow(X)
  P <- ncol(X)
  if (is.null(beta0)) {
    beta0 <- rep(0, P) 
  }
  if (is.null(Sigma0)) {
    Sigma0 <- diag(1e6, P)
  }
  Sigma0_inv <- solve(Sigma0)
  Sigma0_inv_beta0 <- Sigma0_inv %*% beta0
  total_iter <- iter_warmup + iter_sampling
  
  beta_current <- solve(t(X) %*% X) %*% t(X) %*% Y_control
  residuals_init <- Y_control - X %*% beta_current
  ssr_init <- sum(residuals_init^2)
  sigma2_current <- ssr_init / (N - P)
  
  beta_samples_storage <- matrix(NA, nrow = iter_sampling, ncol = P)
  colnames(beta_samples_storage) <- covariate_names # Assign names for clarity
  sigma2_samples_storage <- numeric(iter_sampling)
  
  for (iter in 1:total_iter) {
    
    XtX <- t(X) %*% X # X'X matrix
    Xty <- t(X) %*% Y_control # X'Y vector
    post_beta_prec <- Sigma0_inv + XtX / sigma2_current
    post_beta_chol <- chol(post_beta_prec)
    post_beta_cov <- chol2inv(post_beta_chol)
    post_beta_mean <- post_beta_cov %*% (Sigma0_inv_beta0 + Xty / sigma2_current)
    beta_new <- MASS::mvrnorm(1, mu = post_beta_mean, Sigma = post_beta_cov)
    
    residuals_new <- Y_control - X %*% beta_new
    ssr_new <- sum(residuals_new^2)
    post_alpha_n <- alpha0 + N / 2
    post_delta_n <- delta0 + ssr_new / 2
    gamma_sample <- rgamma(1, shape = post_alpha_n, rate = post_delta_n)
    sigma2_new <- 1 / gamma_sample
   
    # --- Store results (if iteration is past warmup phase) ---
    if (iter > iter_warmup) {
      store_idx <- iter - iter_warmup
      beta_samples_storage[store_idx, ] <- beta_new
      sigma2_samples_storage[store_idx] <- sigma2_new
    }
    
    beta_current <- beta_new
    sigma2_current <- sigma2_new
    
  } 

  sigma_samples_storage <- sqrt(sigma2_samples_storage)
  results_df <- as.data.frame(beta_samples_storage)
  results_df$sigma <- sigma_samples_storage
  
  keep_idx <- seq(1, nrow(results_df), by = thin)
  results_df <- results_df[keep_idx, ]
  
  return(results_df)
}



compute_bayes_ppp_w <- function(Y_ext, X_ext, post_param, K = 100, seed){
  
  set.seed(seed)
  
  X_ext_mat <- cbind(1, X_ext)
  colnames(X_ext_mat)[1] <- "(Intercept)"
  N_ext <- length(Y_ext)
  M <- nrow(post_param)
  weights <- numeric(N_ext)       
  param_names_ordered <- colnames(X_ext_mat)
  beta_samples <- as.matrix(post_param[, param_names_ordered])
  sigma_samples <- post_param$sigma
  
  for (i in 1:N_ext) {
    y_obs_i <- Y_ext[i]          
    x_vec_i <- X_ext_mat[i, ]    
    compat_scores_i <- numeric(M)
    
    for (m in 1:M) {
      beta_vec_m <- beta_samples[m, ] 
      sigma_m <- sigma_samples[m]
      mu_pred_im <- sum(beta_vec_m * x_vec_i) 
      
      p_obs_im <- dnorm(y_obs_i, mean = mu_pred_im, sd = sigma_m)
      y_pred_ikm <- rnorm(K, mean = mu_pred_im, sd = sigma_m)
      p_pred_ikm <- dnorm(y_pred_ikm, mean = mu_pred_im, sd = sigma_m)
      compat_scores_i[m] <- mean(p_pred_ikm <= p_obs_im)
    } 
    
    weights[i] <- mean(compat_scores_i)
    
  }
  
  return(weights)
}



compute_bayes_ppp_estimator <- function(data, seed, stan_model){
  
  data_control <- data %>% filter(Group == "Control")
  Y_control <- data_control$Y
  X_control <- data_control %>% select(X, X_cat) %>% as.matrix()
  data_ext <- data %>% filter(Group == "External")
  Y_ext <- data_ext$Y
  X_ext <- data_ext %>% select(X, X_cat) %>% as.matrix()
  post_param_sample <- compute_post_param_gibbs(Y_control, X_control, seed = seed)
  w <- compute_bayes_ppp_w(Y_ext, X_ext, post_param_sample, seed = seed)
  data_ext$w <- w

  trial_data <- data %>% filter(Group != "External")
  trial_data$w <- 1
  data_final <- rbind(data_ext, trial_data)
  
  data_lst <- list(N = nrow(data_final), 
                   y = data_final$Y, 
                   x = data_final$X,
                   x_cat = data_final$X_cat,
                   z = data_final$Z, 
                   w = data_final$w)
  
  fit <- suppressWarnings({rstan::sampling(object = stan_model, 
                                           data = data_lst, 
                                           chains = 1, warmup=3000, iter=5000, thin=10, seed = seed, 
                                           verbose = FALSE, refresh = 0)})
  
  theta_post <- rstan::extract(fit, pars = "theta")$theta
  
  return(theta_post)
}