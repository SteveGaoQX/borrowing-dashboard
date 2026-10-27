// Hierarchical commensurate prior for a continuous endpoint (docs/design/CONTINUOUS_ENDPOINT.md, stage 3): the model of
// commensurate_logit.stan and psborrow2's normal outcome, on the arm means with the arm sds treated as known:
//   ybar_h ~ normal(mu_ext, se_h),  ybar_c ~ normal(mu_c, se_c),  ybar_t ~ normal(mu_c + beta_trt, se_t),
//   mu_c ~ normal(mu_ext, 1 / sqrt(tau)),  tau ~ gamma(tau_a, tau_b),  mu_ext ~ normal(mu0, sd0),  beta_trt ~ normal(b0, sd_trt).
// mu_c is integrated out analytically: given (mu_ext, beta_trt, tau), ybar_c ~ normal(mu_ext, sqrt(1/tau + se_c^2)) and
// ybar_t | ybar_c is normal (the stable conditional form below, no cancellation for small tau); mu_c is then drawn from
// its normal full conditional in generated quantities. Same posterior as sampling mu_c, without the funnel between tau
// and mu_c. tau_fixed > 0 holds the precision fixed (degenerate checks); has_ext = 0 drops the external likelihood.
data {
  real ybar_c;  real<lower=0> se_c;
  real ybar_t;  real<lower=0> se_t;
  int<lower=0, upper=1> has_ext;  real ybar_h;  real<lower=0> se_h;
  real mu0;  real<lower=0> sd0;
  real b0;  real<lower=0> sd_trt;
  real<lower=0> tau_a;  real<lower=0> tau_b;
  real<lower=0> tau_fixed;
}
parameters {
  real mu_ext;
  real beta_trt;
  array[tau_fixed > 0 ? 0 : 1] real<lower=0> tau_free;
}
transformed parameters {
  real<lower=0> tau = tau_fixed > 0 ? tau_fixed : tau_free[1];
}
model {
  real k = 1 / (1 + tau * square(se_c));     // weight of ybar_c - mu_ext in E[ybar_t | ybar_c]
  mu_ext ~ normal(mu0, sd0);
  beta_trt ~ normal(b0, sd_trt);
  if (tau_fixed <= 0) tau_free[1] ~ gamma(tau_a, tau_b);
  if (has_ext) ybar_h ~ normal(mu_ext, se_h);
  ybar_c ~ normal(mu_ext, sqrt(1 / tau + square(se_c)));
  ybar_t ~ normal(mu_ext + beta_trt + k * (ybar_c - mu_ext), sqrt(square(se_t) + k * square(se_c)));
}
generated quantities {
  real mean_control;
  {
    real prec = tau + 1 / square(se_c) + 1 / square(se_t);
    mean_control = normal_rng((tau * mu_ext + ybar_c / square(se_c) + (ybar_t - beta_trt) / square(se_t)) / prec, sqrt(1 / prec));
  }
  real mean_treatment = mean_control + beta_trt;
  real mean_external = mu_ext;
  real mean_difference = beta_trt;
}
