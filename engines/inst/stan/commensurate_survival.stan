// Pooled historical control and current trial, piecewise exponential PH model.
// One precision tau is shared across intervals. Historical observations affect
// the treatment only through the current-control hazards, never through beta.
data {
  int<lower=1> K;
  array[K] int<lower=0> d_h;
  array[K] int<lower=0> d_c;
  array[K] int<lower=0> d_t;
  vector<lower=0>[K] e_h;
  vector<lower=0>[K] e_c;
  vector<lower=0>[K] e_t;
  real baseline_mean;
  real<lower=0> baseline_sd;
  real beta_mean;
  real<lower=0> beta_sd;
  real<lower=0> tau_shape;
  real<lower=0> tau_rate;
  real<lower=0> tau_fixed;
}
parameters {
  vector[K] theta_h;
  vector[K] z_c;
  real beta;
  array[tau_fixed > 0 ? 0 : 1] real<lower=0> tau_free;
}
transformed parameters {
  real<lower=0> tau = tau_fixed > 0 ? tau_fixed : tau_free[1];
  // Non-centred form: theta_c[k] | theta_h[k], tau ~ Normal(theta_h[k], 1/sqrt(tau)).
  vector[K] theta_c = theta_h + z_c / sqrt(tau);
}
model {
  theta_h ~ normal(baseline_mean, baseline_sd);
  z_c ~ std_normal();
  beta ~ normal(beta_mean, beta_sd);
  if (tau_fixed <= 0) tau_free[1] ~ gamma(tau_shape, tau_rate);
  for (k in 1:K) {
    // PWE contribution per arm: events * log(hazard) - exposure * hazard.
    target += d_h[k] * theta_h[k] - e_h[k] * exp(theta_h[k]);
    target += d_c[k] * theta_c[k] - e_c[k] * exp(theta_c[k]);
    target += d_t[k] * (theta_c[k] + beta) - e_t[k] * exp(theta_c[k] + beta);
  }
}
