# ' Multinomial/Gaussian model-based weights
#'
#' Returns weights computed based on the joint distribution of discrete and continuous variables 
#' 
#'
#' @param cat.v matrix of categorical variables 
#' @param cont.v matrix of continuous variables
#' @param s.ind study index; 1 for current, 0 for historical
#' @return vector of weights
compute_gmahalanobis_weight_golchi <- function(cat.v, cont.v, s.ind) {
  
  cont.v1 = cont.v[s.ind==1,, drop = FALSE]
  z = apply(cat.v, 1, paste, collapse = '')
  z = as.numeric(as.factor(z))
  z1 = z[s.ind==1]
  lev = sort(unique(z1))
  
  if(ncol(cont.v) == 1) {
    mu = mean(cont.v1[z1==1,])
    Sigma = var(cont.v1[z1==1,])
  } else {
    mu = apply(cont.v1[z1==1,], 2, mean)
    Sigma = cov(cont.v1[z1==1,])
  }
  
  for (i in 2:length(lev)) {
    if(ncol(cont.v) == 1) {
      mu = c(mu, mean(cont.v1[z1==i,]))
      Sigma = c(Sigma, var(cont.v1[z1==i,]))
    } else {
      mu = rbind(mu, apply(cont.v1[z1==i,], 2, mean))
      Sigma = Matrix::bdiag(Sigma, cov(cont.v1[z1==i,]))
    }
  }

  px = c()
  for (j in lev) {
    px[j] = mean(z1==j)
  }
  px[is.na(px)] = 0
  
  pars = list(mu = mu, Sigma = Sigma, px = px)
  w = rep(NA, length(z))
  for (i in 1:length(lev)) {
    
    if(ncol(cont.v) == 1) {
      
      w[z==i] = px[i]*dnorm(cont.v[z==i,], mu[i], sqrt(Sigma[i]))
      
    } else {
      
      w[z==i] = px[i]*apply(cont.v[z==i, ], 1, 
                            mvtnorm::dmvnorm, 
                            mean = mu[i,], 
                            sigma = matrix(Sigma[(2*(i-1)+1):(2*i), (2*(i-1)+1):(2*i)], 2, 2))
      
    }
    
  }
  w[is.na(w)] = 0  
  w[w == Inf] = 1
  w[w>1] = 1
  u = max(w[w<1])
  w[w==1] = u
  w = (w - min(w))/(max(w) - min(w))
  out = list(pars = pars, weights = w)
  
  return(out)
}



compute_golchi <- function(data, seed, stan_model, trunc_q = 0.2){
  
  sub_data <- data %>% filter(Group %in% c("External", "Control"))
  w <- compute_gmahalanobis_weight_golchi(sub_data[, "X_cat", drop = FALSE], 
                                          sub_data[, c("Y", "X"), drop = FALSE], 
                                          sub_data$C)$weights
  sub_data$w <- w
  if(trunc_q > 0){
    cut_point <- quantile(sub_data[sub_data$C==1, "w"], trunc_q)
    sub_data$w[(sub_data$E == 1) & (sub_data$w < cut_point)] <- 0
  }
  sub_data$w <- ifelse(sub_data$C == 1, 1, sub_data$w)
  treatment_data <- data %>% filter(Group == "Treatment")
  treatment_data$w <- 1
  data_final <- rbind(sub_data, treatment_data)
  data_lst <- list(N = nrow(data_final), 
                   y = data_final$Y, 
                   x = data_final$X,
                   x_cat = data_final$X_cat,
                   z = data_final$Z, 
                   w = data_final$w)
  fit <- suppressWarnings({rstan::sampling(object = stan_model, 
                                 data = data_lst, 
                                 chains = 1, warmup=2000, iter=3000, thin=5, seed = seed, 
                                 verbose = FALSE, refresh = 0)})
  theta_post <- rstan::extract(fit, pars = "theta")$theta
  
  return(theta_post)
}