// Case-weighted power prior, continuous endpoint (38_engine_cwpp_continuous.R). This is weighted_lm.stan from the RWD_lang
// project (codebase/own_projects/RWD_lang/R/func/methods/weighted_lm.stan) with one change: its two fixed covariates x and
// x_cat (coefficients beta and gamma) are replaced by a covariate matrix X with one coefficient per column. The priors,
// the weighted target (each record's whole normal log density times its weight, sigma included) and the parameterisation
// are otherwise the same.
data {
  int<lower=1> N;
  int<lower=1> P;
  vector[N] y;
  matrix[N, P] X;
  vector[N] z;
  vector<lower = 0, upper = 1>[N] w;
}
parameters {
  real theta;
  vector[P] beta;
  real beta0;
  real<lower = 0> sig;
}
model {
  theta ~ normal(0, 1000);
  beta ~ normal(0, 1000);
  beta0 ~ normal(0, 1000);
  sig ~ cauchy(0, 1000);
  for (n in 1:N) target += w[n] * normal_lpdf(y[n] | beta0 + theta * z[n] + X[n] * beta, sig);
}
