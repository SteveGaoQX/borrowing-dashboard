// Hierarchical commensurate prior for a binary endpoint, two-arm current trial, external (historical) controls.
// Same model as psborrow2's logit_hcp (Hobbs et al. 2011; Viele et al. 2014):
//   logit p_ext = alpha_ext,  logit p_c = alpha_c,  logit p_t = alpha_c + beta_trt,
//   alpha_c ~ normal(alpha_ext, 1/sqrt(tau)),  tau ~ gamma(a, b)  (precision = commensurability),
//   alpha_ext ~ normal(mu0, sd0),  beta_trt ~ normal(0, sd_trt).
// Non-centred parameterisation (alpha_c = alpha_ext + z / sqrt(tau)) removes the funnel between tau and alpha_c
// that a vague gamma prior creates; the posterior is identical. Counts enter through binomial likelihoods
// (sufficient statistics). tau_fixed > 0 holds the precision fixed (degenerate checks); n_h = 0 drops the
// external likelihood (current-only reference fit).
data {
  int<lower=0> n_c;  int<lower=0, upper=n_c> x_c;
  int<lower=0> n_t;  int<lower=0, upper=n_t> x_t;
  int<lower=0> n_h;  int<lower=0, upper=n_h> x_h;
  real mu0; real<lower=0> sd0;
  real<lower=0> sd_trt;
  real<lower=0> tau_a; real<lower=0> tau_b;
  real<lower=0> tau_fixed;
}
parameters {
  real alpha_ext;
  real z_c;                                   // standardised deviation of the current control log-odds
  real beta_trt;
  array[tau_fixed > 0 ? 0 : 1] real<lower=0> tau_free;
}
transformed parameters {
  real<lower=0> tau = tau_fixed > 0 ? tau_fixed : tau_free[1];
  real alpha_c = alpha_ext + z_c / sqrt(tau);
}
model {
  alpha_ext ~ normal(mu0, sd0);
  beta_trt ~ normal(0, sd_trt);
  z_c ~ std_normal();
  if (tau_fixed <= 0) tau_free[1] ~ gamma(tau_a, tau_b);
  if (n_h > 0) x_h ~ binomial_logit(n_h, alpha_ext);
  x_c ~ binomial_logit(n_c, alpha_c);
  x_t ~ binomial_logit(n_t, alpha_c + beta_trt);
}
generated quantities {
  real p_control = inv_logit(alpha_c);
  real p_treatment = inv_logit(alpha_c + beta_trt);
  real p_external = inv_logit(alpha_ext);
  real risk_difference = p_treatment - p_control;
  real log_odds_ratio = beta_trt;
}
