// PROTOTYPE (B6, not wired into the platform): PS-adjusted hierarchical commensurate prior, binary endpoint,
// participant-level data with covariates. Model as psborrow2's logit_hcp (and A4's commensurate_logit.stan, plus
// covariates and weights):
//   logit P(y_i = 1) = alpha_src(i) + beta_trt * trt_i + x_i' beta,   src = current (1) or external (2),
//   alpha_c ~ normal(alpha_ext, 1 / sqrt(tau)),  tau ~ gamma(tau_a, tau_b)  (precision = commensurability),
//   alpha_ext ~ normal(mu0, sd0), beta_trt ~ normal(0, sd_trt), beta ~ normal(0, sd_cov).
// Each patient's log-likelihood is multiplied by w_i (PS weight; 1 for trial patients; all 1 for a matched cohort).
// tau integrated out: with delta = alpha_c - alpha_ext, delta | tau ~ N(0, 1/tau) and tau ~ Gamma(a, b) (rate b) give
// the marginal prior delta ~ Student-t(2a, 0, sqrt(b/a)) exactly, and tau | delta ~ Gamma(a + 1/2, b + delta^2/2).
// The sampler works on (alpha_ext, delta, beta_trt, beta) only, so the tau-delta funnel of both the centred form
// (psBayesborrow, psborrow2) and the non-centred form (A4's commensurate_logit.stan) is gone; tau is drawn from its
// exact conditional in generated quantities, so the joint posterior is the same model's.
// tau_fixed > 0 fixes tau (as A4's survival engine): delta ~ N(0, 1/tau_fixed), no funnel either; 0 estimates tau.
// generated quantities: marginal (covariate-standardised) control and treatment response rates over the current
// trial's patients, and their difference, so that the result can sit next to the platform's other methods.
data {
  int<lower=1> N;
  array[N] int<lower=0, upper=1> y;
  vector[N] trt;
  vector[N] ext;                 // 1 = external control
  int<lower=0> P;
  matrix[N, P] X;                // covariates (centred by the caller)
  vector<lower=0>[N] w;
  int<lower=1> N_cur;            // the current-trial rows, for standardisation
  matrix[N_cur, P] X_cur;
  real mu0; real<lower=0> sd0;
  real<lower=0> sd_trt; real<lower=0> sd_cov;
  real<lower=0> tau_a; real<lower=0> tau_b;
  real<lower=0> tau_fixed;
}
parameters {
  real alpha_ext;
  real delta;                    // alpha_c - alpha_ext, the baseline gap
  real beta_trt;
  vector[P] beta;
}
transformed parameters {
  real alpha_c = alpha_ext + delta;
}
model {
  vector[N] lp = (1 - ext) * alpha_c + ext * alpha_ext + trt * beta_trt + X * beta;
  alpha_ext ~ normal(mu0, sd0);
  beta_trt ~ normal(0, sd_trt);
  beta ~ normal(0, sd_cov);
  if (tau_fixed > 0) delta ~ normal(0, 1 / sqrt(tau_fixed));
  else delta ~ student_t(2 * tau_a, 0, sqrt(tau_b / tau_a));
  for (i in 1:N) target += w[i] * bernoulli_logit_lpmf(y[i] | lp[i]);
}
generated quantities {
  real<lower=0> tau = tau_fixed > 0 ? tau_fixed : gamma_rng(tau_a + 0.5, tau_b + square(delta) / 2);
  real p_control;
  real p_treatment;
  real risk_difference;
  {
    vector[N_cur] eta = alpha_c + X_cur * beta;
    p_control = mean(inv_logit(eta));
    p_treatment = mean(inv_logit(eta + beta_trt));
  }
  risk_difference = p_treatment - p_control;
}
