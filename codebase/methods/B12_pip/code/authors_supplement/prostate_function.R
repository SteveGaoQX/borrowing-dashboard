prior_pred_mix <- function(y, N, S, X, p, threshold,
                           prior_inf_location,
                           prior_inf_sd,
                           prior_noninf_location,
                           prior_noninf_sd){
  
  psi_sel <- seq(0, 1, by = 0.1)
  p_value <- c()  
  for (j in 1:length(psi_sel)){
    
    beta_prior <- matrix(NA, S, p)
    mu_prior <- matrix(NA, S, N)
    sigma <- c()
    y_prior <- matrix(NA, S, N)
    y_prior_int <- matrix(NA, S, N)
    ind <- c()
    
      
      sigma <- abs(rcauchy(S, 0, 2.5))
      ind <- rbinom(S, 1, prob = psi_sel[j])
      beta_prior_noninf <- rnorm(S, prior_noninf_location, prior_noninf_sd)   # weakly infromative
      beta_prior_inf <- rnorm(S, prior_inf_location, prior_inf_sd)  # strongly informative
      beta <- cbind(beta_prior_inf, beta_prior_noninf)
      
      
      for (s in 1:S){
        beta_prior[s,1] <- beta[s,ind[s]+1]
        beta_prior[s, 2:9] <- rmvnorm(1, rep(0, p-1), 2.5*diag(p-1))
        mu_prior[s,] <-   as.matrix(X)%*%beta_prior[s, ] 
        y_prior[s,] <- rmvnorm(1, mu_prior[s,],  sigma[s]*diag(N))
        y_prior_int[s,] <- rmvnorm(1, as.matrix(X)[,1]*beta_prior[s,1]+
                                   as.matrix(X)[,2:9]%*% as.vector(summ$coefficients[,1])[2:9], 
                                 sigma[s]*diag(N))
      }
    # build statistic T for the intercept
    #    #X^TX
    #    #X^Ty è  la somma degli y
    
    T_int <- apply(y_prior_int, 1 ,sum)
    T_0 <- round(sum(y),2)
    hh<-hist(T_int, breaks=N)
    cand <- which.min(abs(as.double(hh$mids)-T_0))
    abline(v=T_0)
    m_t0<-hh$counts[cand]/N
    p_value[j]<-sum(hh$counts[ hh$counts/N  <m_t0])/S
  }
  
  ind_p_value <- c(1:length(psi_sel))
  final_ind <- (1:length(psi_sel))[p_value>threshold]
  psi <- psi_sel[final_ind[which.min(p_value[final_ind])]]
  
  if (length(psi)==0){
    psi = 1
  }
  
  
  
  
  return(list(y_prior=y_prior,
              y_prior_int = y_prior_int, 
              T_int = T_int,
              T_0 = T_0, 
              beta_prior = beta_prior,
              p_value = p_value,
              psi =psi)) 
}
