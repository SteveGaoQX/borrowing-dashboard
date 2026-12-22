// Hierarchical commensurate prior for a binary endpoint, two-arm current trial, external (historical) controls.
// Same model as psborrow2's logit_hcp (Hobbs et al. 2011; Viele et al. 2014):
//   logit p_ext = alpha_ext,  logit p_c = alpha_c,  logit p_t = alpha_c + beta_trt,
//   alpha_c ~ normal(alpha_ext, 1/sqrt(tau)),  tau ~ gamma(a, b)  (precision = commensurability),
//   alpha_ext ~ normal(mu0, sd0),  beta_trt ~ normal(0, sd_trt).
// tau estimated: centred, alpha_c ~ normal(alpha_ext, 1/sqrt(tau)), as psborrow2 (with the counts informative about
// both control log-odds, far fewer divergent transitions than non-centred under the vague gamma prior). tau fixed:
// non-centred, alpha_c = alpha_ext + z / sqrt(tau), which stays well-behaved for very large or very small fixed
// values. Both give the same posterior. Counts enter through binomial likelihoods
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
  array[tau_fixed > 0 ? 0 : 1] real alpha_c_free;   // tau estimated: the current control log-odds (centred)
  array[tau_fixed > 0 ? 1 : 0] real z_c;            // tau fixed: its standardised deviation (non-centred)
  real beta_trt;
  array[tau_fixed > 0 ? 0 : 1] real<lower=0> tau_free;
}
transformed parameters {
  real<lower=0> tau = tau_fixed > 0 ? tau_fixed : tau_free[1];
  real alpha_c = tau_fixed > 0 ? alpha_ext + z_c[1] / sqrt(tau) : alpha_c_free[1];
}
model {
  alpha_ext ~ normal(mu0, sd0);
  beta_trt ~ normal(0, sd_trt);
  if (tau_fixed > 0) {
    z_c[1] ~ std_normal();
  } else {
    tau_free[1] ~ gamma(tau_a, tau_b);
    alpha_c_free[1] ~ normal(alpha_ext, 1 / sqrt(tau));
  }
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
