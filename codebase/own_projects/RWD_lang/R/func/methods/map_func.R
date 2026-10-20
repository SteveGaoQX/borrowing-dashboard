compute_map <- function(data, seed, stan_model){
  
  data$Trial <- ifelse(data$Group != "External", 1, 0)
  
  data_lst <- list(N = nrow(data), 
                   y = data$Y, 
                   x = data$X,
                   x_cat = data$X_cat,
                   z = data$Z, 
                   Z = data[, c("Trial", "E")])
  
  fit <- suppressWarnings({rstan::sampling(object = stan_model, 
                                           data = data_lst, 
                                           chains = 1, warmup=2000, iter=3000, thin=5, seed = seed, 
                                           verbose = FALSE, refresh = 0)})
  
  theta_post <- rstan::extract(fit, pars = "theta")$theta
  
  return(theta_post)
}