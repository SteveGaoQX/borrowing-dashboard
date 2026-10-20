prior_pred <- function(y, N, n_i, S, z.x,
                           prior_inf_intercept_location,
                           prior_inf_intercept_sd,
                           prior_inf_location,
                           prior_sd,
                           component = c("alpha", "beta")){
  
    consistent_estimates <- stan_glm(y/n_i~ z.x, family =binomial(link="logit"), weights= n_i)
    beta_prior <- c()
    alpha_prior <- c()
    
    # la dimensione 2 è per simulare prima con intercetta
    # stimata e poi con beta stimato da glm
    mu_prior <- array(NA, c(S, N, 2))
    y_prior<- array(NA, c(S, N, 2))
    ind <- c()
    alpha_prior <- rnorm(S, prior_inf_intercept_location, prior_inf_intercept_sd)
    beta_prior <- rnorm(S, prior_inf_location, prior_sd) # weakly informative
    
    for (s in 1:S){
        # sostituisco a intercetta una stima consistente
        mu_prior[s,,1] <- as.double(consistent_estimates$coefficients[1]) + z.x*beta_prior[s]
        # sostituisco a beta una stima consistente
        mu_prior[s,,2] <-  alpha_prior[s] + z.x*as.double(consistent_estimates$coefficients[2])
        y_prior[s,,1] <- rbinom(N, n_i[1], p = exp(mu_prior[s,,1])/(1+exp(mu_prior[s,,1])))
        y_prior[s,,2] <- rbinom(N, n_i[1], p = exp(mu_prior[s,,2])/(1+exp(mu_prior[s,,2])))
    }
    
    # valori osservati delle statustiche sufficienti
    T_0 <- c( sum(y*z.x), sum(y))
    if (component=="alpha"){
      csel =2   # check per alpha simulato
      hh <- hist(apply(y_prior[,,csel], 1, sum), 
                 main =  bquote(sum(y)),
                 xlab=expression(sum(y)), breaks=40, probability =TRUE,
                 col="gray", border= "black")
      abline(v=T_0[csel], col="red", lwd =2)
      tab_values <- table(apply(y_prior[,,csel], 1, sum))
      cand <- which.min(abs(as.double(names(tab_values))-T_0[csel]))
      m_t0<-as.double(tab_values[cand])/S
      p_value<-sum(as.double(tab_values)[ as.double(tab_values[cand])/S  <=m_t0])/S
    }else if (component =="beta"){
      csel=1    # check per beta simulato
      hh <- hist(apply(y_prior[,,csel]*z.x, 1, sum), 
                 main =  bquote(sum(xy)),
                 xlab=expression(sum(xy)), breaks=40, probability =TRUE,
                 col="gray", border= "black")
      abline(v=T_0[csel], col="red", lwd =2)
      tab_values <- table(apply(y_prior[,,csel]*z.x, 1, sum))
      cand <- which.min(abs(as.double(hh$breaks)-T_0[csel]))
      m_t0<-hh$counts[cand]/length(hh$mids)
      p_value<-sum(hh$counts[ hh$counts/length(hh$mids)  <=m_t0])/S
      }
    
    return(list(y_prior = y_prior[,,csel], p_value =p_value)) 
}




prior_pred_mix <- function(y, N, n_i, S, z.x,
                           prior_inf_intercept_location,
                           prior_inf_intercept_sd,
                           prior_inf_location, 
                           prior_noninf_location,
                           prior_inf_sd,
                           prior_noninf_sd,
                           threshold){
  
  #N.B:: questa funzione è programmata solo per beta
  
  # stimo alpha e beta in maniera classica da usare 
  # come plug-in estimators
  consistent_estimates <- glm(y/n_i~ z.x, family =binomial(link="logit"), weights= n_i)
  psi_sel <- seq(0, 1, by = 0.1)
  p_value <- c()
  y_prior_int <- array(NA, c(length(psi_sel), S, N))
  
  for (j in 1:length(psi_sel)){
    beta_prior <- c()
    alpha_prior <- c()
    mu_prior <- matrix(NA, S, N)
    ind <- c()
    alpha_prior <- rnorm(S, prior_inf_intercept_location, prior_inf_intercept_sd)
    ind <- rbinom(S, 1, prob = psi_sel[j])
    beta_prior_noninf <- rnorm(S, prior_noninf_location, prior_noninf_sd)   # weakly infromative
    beta_prior_inf <- rnorm(S, prior_inf_location, prior_inf_sd)  # strongly informative
    beta <- cbind(beta_prior_inf, beta_prior_noninf)
      
      for (s in 1:S){
        beta_prior[s] <- beta[s,ind[s]+1]
        mu_prior[s,] <-  #alpha_prior[s] + 
          as.double(consistent_estimates$coefficients[1])+
          z.x*beta_prior[s] 
       y_prior_int[j,s,] <- rbinom(n, n_i[1], p = exp(mu_prior[s,])/(1+exp(mu_prior[s,])))
      }
    
    T_int <- apply(y_prior_int[j,,]*z.x,1,sum)
    T_0 <- sum(y*z.x)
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
    print("Try decreasing the threshold")
    return(list(y_prior_int=y_prior_int))
    psi = 1
  }else{
  
  kk <- (1:length(psi_sel))[psi == psi_sel]
  final_p_value = p_value[kk]
  
  T_int <- apply(y_prior_int[kk,,]*z.x,1,sum)
  hh <- hist(T_int, breaks =40, col="gray", border ="black",
             main=bquote(sum(xy)),
             xlab=expression(sum(xy)))
  abline(v=T_0, col ="red", lwd =2)
  
  return(list(y_prior_int = y_prior_int, 
              T_int = T_int,
              T_0 = T_0, 
              beta_prior = beta_prior,
              p_value = p_value,
              final_p_value = final_p_value,
              psi = psi,
              kk = kk)) 
  }
}







