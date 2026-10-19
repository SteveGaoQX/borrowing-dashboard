################################################################################
### Loop 1) (idx_outer) Final analysis using commensurate priors ##########################
################################################################################

if (run_com == TRUE){ 
  
  survival.dat <- list(
    N = nrow(sim.split),
    nu = sim.split$nu,
    trt = sim.split$treat,
    X1 = sim.split$age,
    X2 = sim.split$sex2,
    a0 = c(rep(1, times = sum(sim.split$external == 0)), a0), # 8/28/21
    offsetNew = log(sim.split$expo),
    int_d_1 = as.numeric(sim.split$interval == 1),
    int_d_2 = as.numeric(sim.split$interval == 2),
    E = as.numeric(sim.split$external == 0)
  )
  
  skip_to_next <- FALSE
  file <- "com_cauchy.stan"
  mod <- cmdstan_model(file, pedantic = TRUE)
  tryCatch(fit_com_cauchy <- mod$sample(
    data = survival.dat,
    seed = as.integer(idx_scale*idx_samp + idx_outer),
    chains = 2,
    parallel_chains = 2,
    refresh = 0,
    iter_warmup = 500,
    iter_sampling = 2500
  ), error = function(e) {skip_to_next <<- TRUE})
  
  if (skip_to_next == FALSE){
    res_com_cauchy <- fit_com_cauchy$summary("gamma", "mean", sig = ~ mean(. <= 0))
    outermost[idx_outer, c("HR_com_cauchy")] <- as.numeric(exp(res_com_cauchy["mean"]))
    outermost[idx_outer, c("power_com_cauchy")] <- as.numeric(res_com_cauchy["sig"] > 0.975)
    outermost[idx_outer, c("MSE_com_cauchy")] <- (outermost[idx_outer, c("HR_com_cauchy")] - exp(mu2["treat"])) ^ 2
  }
  
  # skip_to_next <- FALSE
  # file <- "com_a0.stan"
  # mod <- cmdstan_model(file, pedantic = TRUE)
  # tryCatch(fit_com_a0 <- mod$sample(
  #   data = survival.dat,
  #   seed = as.integer(idx_scale*idx_samp + idx_outer),
  #   chains = 2,
  #   parallel_chains = 2,
  #   refresh = 0,
  #   iter_warmup = 500,
  #   iter_sampling = 2500
  # ), error = function(e) {skip_to_next <<- TRUE})
  # 
  # if (skip_to_next == FALSE){
  #   res_com_a0 <- fit_com_a0$summary("gamma", "mean", sig = ~ mean(. <= 0))
  #   outermost[idx_outer, c("HR_com_a0")] <- as.numeric(exp(res_com_a0["mean"]))
  #   outermost[idx_outer, c("power_com_a0")] <- as.numeric(res_com_a0["sig"] > 0.975)
  #   outermost[idx_outer, c("MSE_com_a0")] <- (outermost[idx_outer, c("HR_com_a0")] - exp(mu2["treat"])) ^ 2
  # }

} # end commensurate prior