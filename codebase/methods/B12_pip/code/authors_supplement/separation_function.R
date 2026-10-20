prior_pred_mix <- function(y, N, S, x1, x2,
                           prior_inf_location,
                           prior_noninf_location,
                           prior_inf_sd,
                           prior_noninf_sd,
                           threshold){
  
  psi_sel <- seq(0, 1, by = 0.1)
  p_value <- c()
  for (j in 1:length(psi_sel)){
    #vector initialization
    
    beta_prior2 <- c()
    beta_prior <- c()
    alpha_prior <- c()
    mu_prior <- matrix(NA, S, n)
    y_prior_int <- matrix(NA, S, n)
    ind <- c()
    
      
      alpha_prior <- rnorm(S, 0, 10)
      beta_prior <- rnorm(S,0,2.5)
      ind <- rbinom(S, 1, prob = psi_sel[j])
      
        beta_prior2_noninf <- rnorm(S, prior_noninf_location, prior_noninf_sd)   # weakly infromative
        beta_prior2_inf <- rnorm(S, prior_inf_location, prior_inf_sd)  # strongly informative
        beta2 <- cbind(beta_prior2_inf, beta_prior2_noninf)
        
        for (s in 1:S){
        beta_prior2[s] <- beta2[s,ind[s]+1]
        mu_prior[s,] <-  alpha_prior[s] + x1*beta_prior[s]+x2*beta_prior2[s]
        y_prior_int[s,] <- rbinom(n, 1, p = exp(mu_prior[s,])/(1+exp(mu_prior[s,])))
      }
   
    
    # costruisco la statistica T =sum(y*z)
    
    T_int <- apply(y_prior_int*x2,1,sum)
    T_0 <- sum(y*x2)
    hh <- hist(T_int, breaks =30, col="gray", border ="black",
               main=bquote(sum(xy)),
               xlab=expression(sum(xy)))
    abline(v=T_0)
    cand <- which.min(abs(as.double(hh$breaks)-T_0))
    abline(v=T_0)
    m_t0<-hh$counts[cand]/length(hh$mids)
    p_value[j]<-sum(hh$counts[ hh$counts/length(hh$mids)  <m_t0])/S
  }
  
  ind_p_value <- c(1:length(psi_sel))
  final_ind <- (1:length(psi_sel))[p_value>threshold]
  psi <- psi_sel[final_ind[which.min(p_value[final_ind])]]
  
  if (length(psi)==0){
    psi = 1
  }
  
  return(list(y_prior_int = y_prior_int, 
              T_int = T_int,
              T_0 = T_0, 
              beta_prior = beta_prior,
              p_value = p_value,
              psi = psi)) 
}
