// Hierarchical commensurate prior for a binary endpoint, two-arm current trial, external (historical) controls.
// Same structure as psborrow2's logit_hcp model (Hobbs et al. 2011; Viele et al. 2014):
//   logit p_ext = alpha_ext,  logit p_c = alpha_c,  logit p_t = alpha_c + beta_trt,
//   alpha_c ~ normal(alpha_ext, 1/sqrt(tau)),  tau ~ gamma(a, b)  (precision = commensurability),
//   alpha_ext ~ normal(mu0, sd0),  beta_trt ~ normal(0, sd_trt).
// Counts enter through binomial likelihoods (sufficient statistics), which is the same likelihood as one
// Bernoulli row per patient up to a constant. tau_fixed > 0 switches to a fixed precision (degenerate checks).
data {
  int<lower=0> n_c;  int<lower=0, upper=n_c> x_c;      // current control
  int<lower=0> n_t;  int<lower=0, upper=n_t> x_t;      // current treatment
  int<lower=0> n_h;  int<lower=0, upper=n_h> x_h;      // pooled external controls
  real mu0; real<lower=0> sd0;                          // prior on alpha_ext
  real<lower=0> sd_trt;                                  // prior sd on beta_trt (mean 0)
  real<lower=0> tau_a; real<lower=0> tau_b;             // gamma(shape, rate) prior on tau
  real<lower=0> tau_fixed;                               // 0 = estimate tau; > 0 = hold tau at this value
}
parameters {
  real alpha_ext;
  real alpha_c;
  real beta_trt;
  array[tau_fixed > 0 ? 0 : 1] real<lower=0> tau_free;
}
transformed parameters {
  real<lower=0> tau = tau_fixed > 0 ? tau_fixed : tau_free[1];
}
model {
  alpha_ext ~ normal(mu0, sd0);
  beta_trt ~ normal(0, sd_trt);
  if (tau_fixed <= 0) tau_free[1] ~ gamma(tau_a, tau_b);
  alpha_c ~ normal(alpha_ext, 1 / sqrt(tau));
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
