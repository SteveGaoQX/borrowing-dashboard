library(rstan)
library(ggplot2) 
library(StanHeaders)
# library(tidyverse)
library(survival)

source('RMST_rel_func.R')

options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

r = 2

s = 34
S_E = 34*2/3
S_C = 34/3


n_E = 450
n_C = 225

w_down = 0.6

n_RWD = 375

t_erl = n_E/S_E
S_RWD = n_RWD/t_erl


u_Ei = numeric(n_E)
u_Ci = numeric(n_C)
u_RWD = numeric(n_RWD)


for (i in 1:n_E) {
  u_Ei[i] = i/S_E
}

for (i in 1:n_C) {
  u_Ci[i] = i/S_C
}

for (i in 1:n_RWD) {
  u_RWD[i] = i/S_RWD
}



lambda_0 = 0.043
p_lost = 0.05

HR_exp_vec = c(0.7,0.78,0.85,1)
HR_RWD_vec = seq(0.5,2,0.1)
HR_exp = HR_exp_vec[-1]


iter = 500

Exp_result = replicate(length(HR_RWD_vec), vector("numeric", length = iter), simplify = FALSE)


model_exp<-stan_model("PiecewiseExponential.stan")
model_pp<-stan_model("Powerprior_Exp.stan")

ratio_C_RWD_vec = matrix(0, nrow=length(HR_RWD_vec), ncol=iter)
test_ratio_vec = matrix(0, nrow=length(HR_RWD_vec), ncol=iter)

ratio_C_RWD_vec_par = numeric(iter)
test_ratio_vec_par = numeric(iter)



stan_total_iter = 2000
stan_burn_out = 1000
stan_chain_num = 1

args = commandArgs(trailingOnly = TRUE)
cur_num = as.integer(args[1])

HR_RWD = HR_RWD_vec[cur_num]

# print(paste("arg:",cur_num,"current HR_RWD",HR_RWD))

  
for (i in 1:iter) {
  # print(paste("current:",HR_RWD,",i:",i))
  T_E_vec = rexp(n = numeric(n_E), rate = HR_exp*lambda_0)
  C_E_vec = rexp(n = numeric(n_E), rate = HR_exp*lambda_0*(p_lost)/(1-p_lost))
  
  
  Y_E <- pmin(T_E_vec, C_E_vec)
  
  # Construct delta_i = 1 if Y_i = T_i, 0 otherwise
  delta_E <- as.integer(Y_E == T_E_vec) # as.integer() to convert logical TRUE/FALSE to 1/0
  
  
  # Generate event time for control arm
  T_c_vec = rexp(n = numeric(n_C), rate = lambda_0)
  C_c_vec = rexp(n = numeric(n_C), rate = lambda_0*(p_lost)/(1-p_lost))
  
  
  Y_c <- pmin(T_c_vec, C_c_vec)
  
  # Construct delta_i = 1 if Y_i = T_i, 0 otherwise
  delta_c <- as.integer(Y_c == T_c_vec) # as.integer() to convert logical TRUE/FALSE to 1/0
  
  # Generate event time for RWD
  T_RWD_vec = rexp(n = n_RWD, rate = lambda_0 * HR_RWD)
  C_RWD_vec = rexp(n = n_RWD, rate = lambda_0 * HR_RWD*(p_lost)/(1-p_lost))
  
  
  Y_RWD <- pmin(T_RWD_vec, C_RWD_vec)
  
  # Construct delta_i = 1 if Y_i = T_i, 0 otherwise
  delta_RWD <- as.integer(Y_RWD == T_RWD_vec) # as.integer() to convert logical TRUE/FALSE to 1/0
  
  # Create a unified data frame
  data <- data.frame(
    Y_i = c(Y_E, Y_c, Y_RWD),
    delta_i = c(delta_E, delta_c, delta_RWD),
    u_i = c(u_Ei, u_Ci, u_RWD),
    arm = c(rep("E", length(Y_E)), rep("C", length(Y_c)), rep("RWD", length(Y_RWD)))
  )
  
  data$t_i <- data$Y_i + data$u_i
  # Remove rows where t_i < 0
  # data_pos <- data[data$t_i >= 0, ]
  data_pos = data
  data_pos <- data_pos[order(data_pos$t_i),]
  
  w_down <- 0.6 # Example value, adjust based on your definition
  
  # Apply down-weight for RWD data
  data_pos$delta_adjusted <- ifelse(data_pos$arm == "RWD", data_pos$delta_i * w_down, data_pos$delta_i)
  
  
  data_pos$cumsum_delta <- cumsum(data_pos$delta_adjusted)
  
  # Find the index where cumsum_delta reaches or just surpasses d_target
  d_target <- 655 # Example target number of events
  target_index <- which(data_pos$cumsum_delta >= d_target)[1]
  
  t_target = data_pos$t_i[target_index] + 0.000001
  
  data_pos$Y_i <- ifelse(data_pos$t_i > t_target, t_target - data_pos$u_i, data_pos$Y_i)
  data_pos$delta_i <- ifelse(data_pos$t_i > t_target, 0, data_pos$delta_i)
  
  data_pos <- data_pos[data_pos$Y_i >= 0, ]
  
  data_reordered <- data_pos[order(data_pos$arm, decreasing = TRUE),]
  
  
  
  # Extract data for the Experimental arm (E)
  data_E <- data_reordered[data_reordered$arm == "E", ]
  
  # Extract data for the Control arm (C)
  data_C <- data_reordered[data_reordered$arm == "C", ]
  
  # Extract data for the Real-World Data arm (RWD)
  data_RWD <- data_reordered[data_reordered$arm == "RWD", ]
  
  time_vec_E = data_E$Y_i
  # hist(time_vec_E)
  breakpts_E = seq(0,60,5)
  intv_loc_E = find_interval_index(time_vec_E, breakpts_E)
  
  STAN_dat_E<-list(
    num_ppl=length(data_E$Y_i),
    num_cov=0,
    des_mtx=matrix(numeric(0), nrow=length(data_E$Y_i), ncol=0),
    time_evt=data_E$Y_i,
    event_ind=data_E$delta_i,
    num_intv=length(breakpts_E)-1,
    intv_loc=intv_loc_E,
    knots=breakpts_E
  )
  
  init_list <- replicate(stan_chain_num, 
                         list(beta = c(0, 0), h = rep(0.01, length(breakpts_E) - 1)),
                         simplify = FALSE)
  
  fit_E<-sampling(model_exp,
              data=STAN_dat_E,
              iter=stan_total_iter,warmup = stan_burn_out,
              chains = stan_chain_num,
              init = init_list)
  # bayesplot::mcmc_trace(fit_E)
  
  
  fit_E_summary <- summary(fit_E)
  # print(fit_E_summary)
  
  # Accessing specific results, like means of parameters:
  E_beta_means <- fit_E_summary$summary[grepl("beta", rownames(fit_E_summary$summary)), "mean"]
  E_h_means <- fit_E_summary$summary[grepl("h", rownames(fit_E_summary$summary)), "mean"]
  
  rmst_E = calculate_rmst(breakpts_E,56,E_h_means)
  
  # Fitting RWD model
  time_vec_RWD = data_RWD$Y_i
  # hist(time_vec_RWD)
  breakpts_RWD = seq(0,60,5)
  intv_loc_RWD = find_interval_index(time_vec_RWD, breakpts_RWD)
  
  STAN_dat_RWD<-list(
    num_ppl=length(time_vec_RWD),
    num_cov=0,
    des_mtx=matrix(numeric(0), nrow=length(time_vec_RWD), ncol=0),
    time_evt=time_vec_RWD,
    event_ind=data_RWD$delta_i,
    num_intv=length(breakpts_RWD)-1,
    intv_loc=intv_loc_RWD,
    knots=breakpts_RWD
  )
  fit_RWD<-sampling(model_exp,
                data=STAN_dat_RWD,
                iter=stan_total_iter,warmup = stan_burn_out,
                chains = stan_chain_num,
                init = init_list)
  
  fit_RWD_summary <- summary(fit_RWD)
  # bayesplot::mcmc_trace(fit_RWD_summary)
  
  # Accessing specific results, like means of parameters:
  RWD_beta_means <- fit_RWD_summary$summary[grepl("beta", rownames(fit_RWD_summary$summary)), "mean"]
  RWD_h_means <- fit_RWD_summary$summary[grepl("h", rownames(fit_RWD_summary$summary)), "mean"]
  posterior_samples <- extract(fit_RWD)
  
  # Access the samples for RWD_h
  RWD_h_samples <- posterior_samples$base_hz
  rmst_RWD = calculate_rmst(breakpts_RWD,56,RWD_h_means)
  
  # fitting control arm
  time_vec_C = data_C$Y_i
  # hist(time_vec_C)
  breakpts_C = seq(0,60,5)
  intv_loc_C = find_interval_index(time_vec_C, breakpts_C)
  
  STAN_dat_C<-list(
    num_ppl=length(time_vec_C),
    num_cov=0,
    des_mtx=matrix(numeric(0), nrow=length(time_vec_C), ncol=0),
    time_evt=time_vec_C,
    event_ind=data_C$delta_i,
    num_intv=length(breakpts_C)-1,
    intv_loc=intv_loc_C,
    knots=breakpts_C
  )
  
  fit_C<-sampling(model_exp,
              data=STAN_dat_C,
              iter=stan_total_iter,warmup = stan_burn_out,
              chains = stan_chain_num,
              init = init_list)
  fit_C_summary <- summary(fit_C)
  # bayesplot::mcmc_trace(fit_C_summary)
  
  # Accessing specific results, like means of parameters:
  C_beta_means <- fit_C_summary$summary[grepl("beta", rownames(fit_C_summary$summary)), "mean"]
  C_h_means <- fit_C_summary$summary[grepl("h", rownames(fit_C_summary$summary)), "mean"]
  # summary(RWD_h_samples)
  # hist(RWD_h_samples[,3])
  rmst_C = calculate_rmst(breakpts_C,56,C_h_means)
  
  
  ratio_C_RWD = rmst_RWD/rmst_C
  
  # ratio_C_RWD_vec[HR_RWD, i] = ratio_C_RWD
  ratio_C_RWD_vec_par[i] = ratio_C_RWD
  
  
  # if(ratio_C_RWD > 1){
  #   ratio_C_RWD = 1/ratio_C_RWD
  # }
  # 
  w = abs(ratio_C_RWD - 1)
  
  
  
  hybrid_model_STAN = list(
    num_ppl_ctr = length(time_vec_C),
    time_evt_ctr = time_vec_C,
    event_ind_ctr = data_C$delta_i,
    intv_loc_ctr = intv_loc_C,
    num_ppl_his = length(time_vec_RWD),
    time_evt_his = time_vec_RWD,
    event_ind_his = data_RWD$delta_i,
    intv_loc_his = intv_loc_RWD,
    num_cov=0,
    num_intv=length(breakpts_C)-1,
    alpha = w,
    des_mtx_ctr = matrix(numeric(0), nrow=length(time_vec_C), ncol=0),
    des_mtx_his = matrix(numeric(0), nrow=length(time_vec_RWD), ncol=0),
    knots=breakpts_C
  )
  fit_hybrid<-sampling(model_pp,
                   data=hybrid_model_STAN,
                   iter=stan_total_iter,warmup = stan_burn_out,
                   chains = stan_chain_num,
                   init = init_list)
  fit_hybrid_summary <- summary(fit_hybrid)
  # print(fit_C_summary)
  # Accessing specific results, like means of parameters:
  hybrid_beta_means <- fit_hybrid_summary$summary[grepl("beta", rownames(fit_hybrid_summary$summary)), "mean"]
  hybrid_h_means <- fit_hybrid_summary$summary[grepl("h", rownames(fit_hybrid_summary$summary)), "mean"]
  rmst_hybrid = calculate_rmst(breakpts_C,56,hybrid_h_means)
    
  test_ratio = rmst_E/rmst_hybrid
  
  # test_ratio_vec[HR_RWD, i] = test_ratio
  test_ratio_vec_par[i] = test_ratio
}

# Assuming 'i' is already defined in your script
test_ratio_file_name = paste0("./result/test_ratio_",HR_RWD,"_",i, ".RDS")
ratio_C_RWD_file_name = paste0("./result/ratio_C_RWD_",HR_RWD,"_",i, ".RDS")

# Ensure the 'result' directory exists or create it
if (!dir.exists("./result")) {
  dir.create("./result")
}

# Save the objects to .RDS files
saveRDS(test_ratio_vec_par, file = test_ratio_file_name)
saveRDS(ratio_C_RWD_vec_par, file = ratio_C_RWD_file_name)

























