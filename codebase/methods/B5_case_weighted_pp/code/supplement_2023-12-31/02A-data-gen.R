h_n      <- h_n_vec[idx_scale] # 2023-12-11
x.t      <- x_t_vec[idx_scale] # 2023-12-11
trt.idx  <- sample(which(X.all$treat == 1), trt_n)
ctrl.idx <- sample(which(X.all$treat == 0 & X.all$external == 0), ctrl_n)
h.idx    <- 1:h_n

if (h_n == 25){
  X3beta <- c(rep(0, trt_n + ctrl_n),
              (X3_vec[idx_scale] == 0) * as.vector(rep(c(log(c(1/((1:8) * 2), (1:8) * 2)), rep(0, length = 34)), each = 1))[c(TRUE,FALSE)] +
                (X3_vec[idx_scale] %in% c(1, 2)) * rep(1, h_n)) * scale_list[idx_scale]
} else {
  X3beta <- c(rep(0, trt_n + ctrl_n),
              (X3_vec[idx_scale] == 0) * rep(c(log(c(1/((1:8) * 2), (1:8) * 2)), rep(0, length = 34)), each = h_n/50) +
                (X3_vec[idx_scale] %in% c(1, 2)) * rep(1, h_n)) * scale_list[idx_scale]
}

# if T1E = 1 then treatment effect set to zero
if (T1E_vec[idx_scale] == 1){ 
  mu2["treat"] <- 0
}


redoLoop <- TRUE

while (redoLoop == TRUE){
  
  ##############################################################################
  ### t.sim ####################################################################
  ##############################################################################
  
  if (x.t > 0){
    
    cut.time.new <- c(0, x.t, 220)
    
    X.long           <- X.all[rep(seq_len(nrow(X.all)), each = length(cut.time.new)), ]
    X.long$interval1 <- rep(c(1, 1, 0), times = nrow(X.all))
    X.long$interval2 <- rep(c(0, 0, 1), times = nrow(X.all))
    X.long$treat     <- X.long$treat * rep(c(0, 1, 1), times = nrow(X.all))
    X.long           <- as.matrix(X.long)
    
    ratemat <- matrix(X.long[, c("treat", cov.names, interval.names)] %*% 
                        mu2[c("treat", cov.names, interval.names)], 
                      ncol = length(cut.time.new), byrow = T)
    ratemat2 <- matrix(rep(theta2, nrow(X.all)), ncol = length(cut.time), byrow = T)
    
    t.sim <- 
      rpwexp(n = trt_n + ctrl_n + h_n,
             time = cut.time.new,
             rate = as.matrix(
               exp(ratemat[c(trt.idx, ctrl.idx, h.idx), ] + 
                     (X3_vec[idx_scale] %in% c(0, 1)) * (matrix(c(rep(0, trt_n + ctrl_n), rep(1, h_n)) * X3beta, ncol = 1) %*% matrix(c(1, 1, 1), ncol = length(cut.time.new), nrow = 1)) + 
                     (X3_vec[idx_scale] %in% c(2)) * (matrix(c(rep(0, trt_n + ctrl_n), rep(1, h_n)) * X3beta, ncol = 1) %*% matrix(c(0, 0, 1), ncol = length(cut.time.new), nrow = 1))
               ))) 
    
  } else {
    
    X.long <- X.all[rep(seq_len(nrow(X.all)), each = length(cut.time)), ]
    for (j in 1:length(cut.time)){
      X.long[, paste0("interval", j)] <- rep(c(rep(0, j - 1), 1, rep(0, length(cut.time) - j)), nrow(X.all))
    }
    X.long <- as.matrix(X.long)
    
    ratemat <- matrix(X.long[, c("treat", cov.names, interval.names)] %*% 
                        mu2[c("treat", cov.names, interval.names)], 
                      ncol = length(cut.time), byrow = T)
    ratemat2 <- matrix(rep(theta2, nrow(X.all)), ncol = length(cut.time), byrow = T)
    
    t.sim <- 
      rpwexp(n = trt_n + ctrl_n + h_n,
             time = cut.time,
             rate = as.matrix(
               exp(ratemat[c(trt.idx, ctrl.idx, h.idx), ] + 
                     (X3_vec[idx_scale] %in% c(0, 1)) * (matrix(c(rep(0, trt_n + ctrl_n), rep(1, h_n)) * X3beta, ncol = 1) %*% matrix(c(1, 1), ncol = length(cut.time), nrow = 1)) + 
                     (X3_vec[idx_scale] %in% c(2)) * (matrix(c(rep(0, trt_n + ctrl_n), rep(1, h_n)) * X3beta, ncol = 1) %*% matrix(c(0, 1), ncol = length(cut.time), nrow = 1))
               ))) 
  }
  
  
  ##############################################################################
  ### c.sim ####################################################################
  ##############################################################################
  
  if (cen_vec[idx_scale] == 0){ # low censoring
    # y.sim <- pmin(t.sim, tail(sort(t.sim))[1])
    c.sim <- rpwexp(n = trt_n + ctrl_n + h_n,
                    rate = as.matrix(exp(ratemat2[c(trt.idx, ctrl.idx, h.idx), ] * 1.4)),  # low censoring
                    time = cut.time)
    y.sim <- c(t.sim[1:(trt_n + ctrl_n)], # RCT all observed
               pmin(t.sim, c.sim)[(trt_n + ctrl_n + 1):(trt_n + ctrl_n + h_n)])
    nu.sim <- as.numeric(y.sim == t.sim)
  }
  
  if (cen_vec[idx_scale] == 1){ # high censoring 
    c.sim <- rpwexp(n = trt_n + ctrl_n + h_n,
                    rate = as.matrix(exp(ratemat2[c(trt.idx, ctrl.idx, h.idx), ] * 0.9)), # high censoring 
                    time = cut.time)
    y.sim <- c(t.sim[1:(trt_n + ctrl_n)], # RCT all observed
               pmin(t.sim, c.sim)[(trt_n + ctrl_n + 1):(trt_n + ctrl_n + h_n)])
    nu.sim <- as.numeric(y.sim == t.sim)
  }
  
  
  ##############################################################################
  ### sim.data #################################################################
  ##############################################################################
  
  # sim.data for all (trt, ctrl, h)
  sim.data           <- data.frame(rbind(cbind(t = y.sim, 
                                               nu = nu.sim,
                                               X.all[c(trt.idx, ctrl.idx, h.idx), 
                                                     c("treat", "external", cov.names)])))
  sim.data$id <- seq.int(nrow(sim.data)) # Add patient ID to sim.data
  
  ##############################################################################
  ### redoLoop ##################################################################
  ##############################################################################
  
  # re-do if fewer than 15% non-censored observations
  # re-do if fewer than 3 censored observations
  # re-do if the maximum external event time is less than the median overall event time
  
  if ((mean(nu.sim[(trt_n + ctrl_n + 1):(trt_n + ctrl_n + h_n)]) < 0.15) | 
      (sum(nu.sim == 0) < 3) |
      (max(sim.data[sim.data$nu == 1 & sim.data$external == 1, "t"]) <= median(sim.data[sim.data$nu == 1, "t"]))){
    redoLoop <- TRUE
  } else {
    redoLoop <- FALSE
  }

}