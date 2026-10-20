data {
  // Current trial data
  int<lower=0> num_ppl_ctr; // Number of people in the current trial
  vector[num_ppl_ctr] time_evt_ctr; // Time of events for the current trial
  int event_ind_ctr[num_ppl_ctr]; // Event indicator for the current trial
  int intv_loc_ctr[num_ppl_ctr]; // Interval indicator for the current trial
  
  // Historical data
  int<lower=0> num_ppl_his; // Number of people in the historical data
  vector[num_ppl_his] time_evt_his; // Time of events for the historical data
  int event_ind_his[num_ppl_his]; // Event indicator for the historical data
  int intv_loc_his[num_ppl_his]; // Interval indicator for the historical data
  
  // Shared data
  int<lower=0> num_cov; // Number of covariates, can be 0 if no design matrix
  int<lower=0> num_intv; // Number of intervals
  real alpha; // mixture weight
  matrix[num_ppl_ctr, num_cov] des_mtx_ctr; // Design matrix for the current trial, can be empty if num_cov == 0
  matrix[num_ppl_his, num_cov] des_mtx_his; // Design matrix for the historical data, can be empty if num_cov == 0
  real knots[num_intv + 1]; // Knots
}


parameters {
  vector[num_cov] coef; // Coefficients for covariates, length 0 if no covariates
  real<lower=0> base_hz[num_intv]; // Baseline hazard for each interval
}

model {
  vector[num_ppl_ctr] exp_lin_pred_ctr; // Exponential of linear predictor, 1 if no covariates
  vector[num_ppl_his] exp_lin_pred_his; // Exponential of linear predictor, 1 if no covariates

  real cum_hz_ctr; // Cumulative hazard
  real log_hz_ctr; // Log hazard
  real log_surv_ctr; // Log survival
  
  real cum_hz_his; // Cumulative hazard
  real log_hz_his; // Log hazard
  real log_surv_his; // Log survival
  
  // Handle case with no covariates
  if (num_cov > 0) {
    exp_lin_pred_ctr = exp(des_mtx_ctr * coef);
    exp_lin_pred_his = exp(des_mtx_his * coef);
  } else {
    exp_lin_pred_ctr = rep_vector(1.0, num_ppl_ctr); // Use 1.0 if no covariates
    exp_lin_pred_his = rep_vector(1.0, num_ppl_his); // Use 1.0 if no covariates
  }
  
  for (i in 1:num_ppl_ctr) {
    cum_hz_ctr = 0;
    if (intv_loc_ctr[i] == 1) {
      cum_hz_ctr = (time_evt_ctr[i] - knots[1]) * base_hz[1];
    } else {
      for (j in 1:(intv_loc_ctr[i] - 1)) {
        cum_hz_ctr += (knots[j + 1] - knots[j]) * base_hz[j];
      }
      cum_hz_ctr += (time_evt_ctr[i] - knots[intv_loc_ctr[i]]) * base_hz[intv_loc_ctr[i]];
    }
    log_hz_ctr = log(base_hz[intv_loc_ctr[i]] * exp_lin_pred_ctr[i]);
    log_surv_ctr = -cum_hz_ctr * exp_lin_pred_ctr[i];
    target += log_hz_ctr * event_ind_ctr[i] + log_surv_ctr;
  }
  
  for (i in 1:num_ppl_his) {
    cum_hz_his = 0;
    if (intv_loc_his[i] == 1) {
      cum_hz_his = (time_evt_his[i] - knots[1]) * base_hz[1];
    } else {
      for (j in 1:(intv_loc_his[i] - 1)) {
        cum_hz_his += (knots[j + 1] - knots[j]) * base_hz[j];
      }
      cum_hz_his += (time_evt_his[i] - knots[intv_loc_his[i]]) * base_hz[intv_loc_his[i]];
    }
    log_hz_his = log(base_hz[intv_loc_his[i]] * exp_lin_pred_his[i]);
    log_surv_his = -cum_hz_his * exp_lin_pred_his[i];
    target += (log_hz_his * event_ind_his[i] + log_surv_his)*alpha;
  }

  if (num_cov > 0) {
    coef ~ normal(0, 4); // Only apply prior if there are covariates
  }
  base_hz ~ gamma(0.1, 0.1);
}
