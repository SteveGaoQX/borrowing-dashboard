rm(list = ls())
ptm <- proc.time()
source("01A-config-design-matrix.R")
source("01B-config-output-containers.R")

if (Sys.getenv("USER") %in% c("ekwiatkowski", "kwiatkoe", "evankwiatkowski", "ek50")) {
  # setwd("/Users/evankwiatkowski/Documents/Documents-C02DC7BFMD6R/NON-MDA-WORK/GitHub/case-adaptive-pp/large-sample-share/2024/UNC/2023-12-22-debug/code")
  Packages <- c("ggplot2", "survival", "ks", 
                #"survminer", 
                "MASS", "hesim", 
                #"rjags", 
                #"psborrow", 
                "cmdstanr",
                "pracma")
  lapply(Packages, library, character.only = TRUE)
  idx_scale <- 3
} else { # longleaf
  # install.packages("survival", lib = "../rpkgs", repos='http://cran.us.r-project.org')
  library(ks, lib.loc = "../rpkgs/")
  library(survival, lib.loc = "../rpkgs/")
  library(psborrow, lib.loc = "../rpkgs/")
  # library(deSolve, lib.loc = "../rpkgs/")
  library(mstate, lib.loc = "../rpkgs/")
  # library(muhaz, lib.loc = "../rpkgs/")
  # library(flexsurv, lib.loc = "../rpkgs/")
  library(hesim, lib.loc = "../rpkgs/")
  library(MASS)
  library(dplyr)
  library(rjags)
  library(cmdstanr)
  library(pracma)
  args <- commandArgs(trailingOnly = TRUE)  # sequence from batch file
  idx_scale  <- as.numeric(args[1]) # set idx_scale
}

### Loop 1) (idx_outer) idx_outer loop for number of simulations (i.e. RCT and external data generated)
# for(idx_outer in 1:idx_samp){
for(idx_outer in 1){
  set.seed(23 * as.integer(mod(idx_scale, 800) * idx_samp + idx_outer))  # 2020-05-19
  
  source("02A-data-gen.R")
  source("02A1-fit-initial-models.R")

  ### Loop 2) (idx) # reps per design (i.e. num of imputations per exposure time interval in external controls)
  innermost  <- matrix(NA, nrow = idx_n, ncol = length(names))
  colnames(innermost) <- names
  a0.outer <- matrix(NA, nrow = nrow(sim.split[sim.split$external == 1, ]), ncol = idx_n)
  for(idx in 1:idx_n){
    lambda <- mvrnorm(1, sim.poisson$coefficients[c(cov.names, interval.names)], 
                      vcov(sim.poisson)[c(cov.names, interval.names), 
                                        c(cov.names, interval.names)])
    theta <- mvrnorm(1, sim.poisson.theta$coefficients[interval.names],
                     vcov(sim.poisson.theta)[interval.names, interval.names])
    
    ### Loop 2) (idx) Add imputation for multiple intervals in historical controls
    sim.split.idx <- sim.split # 2021-08-03
    if (n.seg >= 3){ 
      for(i in which(sim.split.idx$external == 1)){
        for(j in 1:length(inner.t)){
          if (sim.split.idx$nu[i] == 0 & sim.split.idx$interval[i] == j & sim.split.idx$expo[i] == diff[j]){
            temp.t <- rexp(1, rate = exp(as.matrix(sim.split.idx[i, c(cov.names)]) %*%
                                           as.matrix(lambda[c(cov.names)]) + 
                                           lambda[paste0("interval", j)]))
            # temp.c  <- rexp(1, rate = exp(theta[paste0("interval", j)]))
            temp.c  <- rexp(1, rate = exp(theta[paste0("interval", sim.split.idx$interval.cen[i])]))
            temp.y  <- pmin(temp.t, temp.c)
            temp.nu <- as.numeric(temp.y == temp.t)
            sim.split.idx$expo[i] <- diff[j] + temp.y
            sim.split.idx$nu[i]   <- temp.nu # NOT EVEN USED AGAIN 2023-11-19
            
            if (is.na(sim.split.idx$expo[i])){
              print(i)
              print(j)
            }
            
          }
        }
      }
    }
    
    # subset to historical only
    sim.split.h <- sim.split.idx[sim.split.idx$external == 1, ]
    box.p.log <- matrix(NA, ncol = idx_a0_n, nrow = nrow(sim.split.h))
    
    ### Loop 3) (idx_a0) Repetitions per a0 (i.e. number of compatibility scores computed per exposure time interval)
    for (idx_a0 in 1:idx_a0_n){
      lambda <- mvrnorm(1, sim.poisson.lambda$coefficients[c(cov.names, interval.names)], 
                        vcov(sim.poisson.lambda)[c(cov.names, interval.names), 
                                                 c(cov.names, interval.names)])
      theta <- mvrnorm(1, sim.poisson.theta$coefficients[interval.names],
                       vcov(sim.poisson.theta)[interval.names, 
                                               interval.names])
      # debugging code - prevent theta from being positive
      for (i in 1:length(theta)){
        if (theta[i] > 0) theta[i] <- min(theta)
      }
      
      ### Loop 3) (idx_a0) generate y.h.pred incorporating variability in estimating lambda and assess compatibility, use interval + expo
      for(i in 1:nrow(sim.split.h)){
        j <- c(sim.split.h[i, "interval"])
        t.h.pred <- rexp(1E4, rate = exp(as.matrix(sim.split.h[i, c(cov.names)]) %*%
                                           as.matrix(lambda[c(cov.names)]) +
                                           lambda[paste0("interval", j)]))
        # c.h.pred <- rexp(1E4, rate = exp(theta[paste0("interval", j)]))
        if (j == 1){ # 2023-11-19 only works if n.seg == 3
          if (inner.t.cen >= inner.t){
            c.h.pred <- rexp(1E4, rate = exp(theta[paste0("interval",  j)]))
          } else {
            c.h.pred <- rpwexp(1E4, time = cut.time.cen, rate = exp(theta))
          }
        }
        if (j == 2){ # 2023-11-19 only works if n.seg == 3
          if (inner.t >= inner.t.cen){
            c.h.pred <- rexp(1E4, rate = exp(theta[paste0("interval",  j)]))
          } else {
            c.h.pred <- rpwexp(1E4, time = cut.time.cen - cut.time.mod, rate = exp(theta))
          }
        }
        
        y.h.pred <- pmin(t.h.pred, c.h.pred)
        # fhat_outer         <- kde(sqrt(y.h.pred))
        # fhat_predict_outer <- predict(fhat_outer, x = sqrt(y.h.pred))
        # box.p.log[i, idx_a0] <- mean(fhat_predict_outer <= predict(fhat_outer, x = sqrt(sim.split.h$expo[i])))
        fhat_outer         <- kde(log(y.h.pred))
        fhat_predict_outer <- predict(fhat_outer, x = log(y.h.pred))
        box.p.log[i, idx_a0] <- mean(fhat_predict_outer <= predict(fhat_outer, x = log(sim.split.h$expo[i])))
      }
    } # ends for (idx_a0 in 1:idx_a0_n)
    
    
    ### Loop 2) (idx) Compute case-specific weights
    a0 <- rowMeans(box.p.log)
    
    # debugging code - prevent element of a0 from being identically zero
    a0[a0 == 0] <- 1E-6
    
    a0.outer[, idx] <- a0
    sim.split.h$a0 <- a0
    # Compute average weights a0
    innermost[idx, "mean_a0"] <- mean(a0)
    innermost[idx, c("a0_mean_q0.1", "a0_mean_q0.25", "a0_mean_q0.5", "a0_mean_q0.75", "a0_mean_q0.9")] <- quantile(a0, probs = c(0.1, 0.25, 0.5, 0.75, 0.9))
    innermost[idx, "mean_a0_r"] <- mean(rotate3(a0, p = 1))
    innermost[idx, c("a0_mean_r_q0.1", "a0_mean_r_q0.25", "a0_mean_r_q0.5", "a0_mean_r_q0.75", "a0_mean_r_q0.9")] <- quantile(rotate3(a0, p = 1), probs = c(0.1, 0.25, 0.5, 0.75, 0.9))
    innermost[idx, "a0_wt_obs"] <- mean(sim.split.h[sim.split.h$nu == 1, "a0"])
    innermost[idx, "a0_wt_cen"] <- mean(sim.split.h[sim.split.h$nu == 0, "a0"])
    # Compute average weights a0 by interval
    for (j1 in 1:(n.seg - 1)){
      innermost[idx, paste0("a0_wt_int", j1)] <- mean(sim.split.h[sim.split.h[,"interval"] == j1, "a0"])
      innermost[idx, paste0("a0_wt_int", j1, c("_q0.1", "_q0.25", "_q0.5", "_q0.75", "_q0.9"))] <- quantile(sim.split.h[sim.split.h[,"interval"] == j1, "a0"], probs = c(0.1, 0.25, 0.5, 0.75, 0.9))
    }
    
  } # ends for(idx in 1:idx_n) # repetitions per design (i.e. number of imputations per exposure time interval in external controls)
  
  source("02B-commensurate-prior.R")
  
  ### Loop 1) (idx_outer) For each idx_scale and idx_sample, summarize data from idx_n repeats
  innermost <- data.frame(innermost)
  outermost[idx_outer, ] <- colMeans(innermost)
  
  ### Loop 1) (idx_outer) Final analysis using fixed power prior weights & adaptive weights
  for (i in 1:length(ppList)){
    
    # create wts vector
    if (ppList[i] == "a0"){
      wts <- c(rep(1, times = sum(sim.split$external == 0)), rowMeans(a0.outer))
    } else if (substring(ppList[i], 1, 1) == "p"){
      wts <- c(rep(1, times = sum(sim.split$external == 0)), 
               rotate3(x = rowMeans(a0.outer), 
                       p = as.numeric(substring(ppList[i], 2, 4))) *
                 g(x = 2 * mean(a0.outer), 
                   q = as.numeric(substring(ppList[i], 8, 12))))
    } else {
      wts <- c(rep(1, times = sum(sim.split$external == 0)), rep(as.numeric(ppList[i]), sum(sim.split$external == 1)))
    }
    
    if (n.seg >= 3){
      sim.poisson <- glm(formula2,
                         family = poisson(link = "log"),
                         data = sim.split,
                         weights = wts)
    } else {
      sim.poisson <- glm(formula1,
                         family = poisson(link = "log"),
                         data = sim.split,
                         weights = wts)
    }
    
    outermost[idx_outer, paste0(c("HR_", "lower_", "upper_"), ppList[i])] <-
      c(exp(coef(sim.poisson))["treat"],
        exp(coef(sim.poisson)["treat"])*exp(-qnorm(0.975)*summary(sim.poisson)$coefficients["treat", 2]),
        exp(coef(sim.poisson)["treat"])*exp(qnorm(0.975)*summary(sim.poisson)$coefficients["treat", 2]))
    if (ppList[i] == "a0"){
      outermost[idx_outer, "a0_logHR"] <- coef(sim.poisson)["treat"]
      outermost[idx_outer, "SE_a0"] <- summary(sim.poisson)$coefficients["treat", 2]
    }
  }
  
  
  ### Loop 1) (idx_outer) Final analysis using cox model
  cox_formula <- formula(paste("Surv(t, nu) ~ treat + ", paste(cov.names, collapse=" + ")))
  cox <- coxph(cox_formula, data = sim.data[sim.data$external == 0, ])
  # outermost[idx_outer, c("HR_cox", "lower_cox", "upper_cox", paste0(cov.names, "_cox"))] <-
  #   c(exp(coef(cox))["treat"],
  #     exp(coef(cox)["treat"])*exp(-qnorm(0.975)*summary(cox)$coefficients["treat", "se(coef)"]),
  #     exp(coef(cox)["treat"])*exp(qnorm(0.975)*summary(cox)$coefficients["treat", "se(coef)"]),
  #     summary(cox)$coefficients[cov.names, "coef"])
  outermost[idx_outer, c("HR_cox", "lower_cox", "upper_cox")] <-
    c(exp(coef(cox))["treat"],
      exp(coef(cox)["treat"])*exp(-qnorm(0.975)*summary(cox)$coefficients["treat", "se(coef)"]),
      exp(coef(cox)["treat"])*exp(qnorm(0.975)*summary(cox)$coefficients["treat", "se(coef)"]))
  

  
  
  ### Loop 1) (idx_outer) Compute MSE, HR, credible interval width, and power for each analysis method
  for (i in 1:length(nList)){
    outermost[, paste0("MSE_", nList[i])]      <- 
      (outermost[, paste0("HR_", nList[i])] - exp(mu2["treat"])) ^ 2
    outermost[, paste0("CI_width_", nList[i])] <- 
      (outermost[, paste0("upper_", nList[i])] - outermost[, paste0("lower_", nList[i])])
    outermost[, paste0("CI_", nList[i])]       <- 
      (outermost[, paste0("lower_", nList[i])] < exp(mu2["treat"]) & 
         exp(mu2["treat"]) < outermost[, paste0("upper_", nList[i])])
    outermost[, paste0("power_", nList[i])]    <- 
      ((outermost[, paste0("lower_", nList[i])] < 1 & outermost[, paste0("upper_", nList[i])] < 1) 
       # | (outermost[, paste0("lower_", nList[i])] > 1 & outermost[, paste0("upper_", nList[i])] > 1)
      )
  }
  
  outermost[idx_outer, "nu_trt"]  <- sum(sim.data$nu[sim.data$treat == 1 & sim.data$external == 0])
  outermost[idx_outer, "nu_ctrl"] <- sum(sim.data$nu[sim.data$treat == 0 & sim.data$external == 0])
  outermost[idx_outer, "nu_h"]    <- sum(sim.data$nu[sim.data$treat == 0 & sim.data$external == 1])
  
  # scale_list[idx_scale]
  # T1E_vec[idx_scale]
  # X3_vec[idx_scale]
  # cen_vec[idx_scale]
  # x_t_vec[idx_scale]
  # h_n_vec[idx_scale]
  
  outermost[idx_outer, "scale"] <- scale_list[idx_scale]
  outermost[idx_outer, "T1E"]   <- T1E_vec[idx_scale] 
  outermost[idx_outer, "X3"]    <- X3_vec[idx_scale] 
  outermost[idx_outer, "cen"]   <- cen_vec[idx_scale] 
  outermost[idx_outer, "x_t"]   <- x_t_vec[idx_scale]
  outermost[idx_outer, "h_n"]   <- h_n_vec[idx_scale] 
  
  outer_a0[1:length(a0), idx_outer] <- a0
  print(idx_outer)
  
  ### Post) Save output
  if (save_a0 == TRUE){ 
    # write.csv(outer_a0, paste0("../output - a0/",  formatC(idx_scale, width=4, flag="0"), ".csv"))
    write.csv(outer_a0, paste0("../output-a0/",  formatC(idx_scale, width=4, flag="0"), ".csv"))
  }
  # write.csv(c(colMeans(outermost)), paste0("../output/",  formatC(idx_scale, width=4, flag="0"), ".csv")) 
  write.csv(outermost,              paste0("../output/",  formatC(idx_scale, width=4, flag="0"), ".csv")) # 2023-11-19 big mistake, takes too long to read and write large .csv files
  
  
} # ends for(idx_outer in 1:idx_samp)

proc.time() - ptm
