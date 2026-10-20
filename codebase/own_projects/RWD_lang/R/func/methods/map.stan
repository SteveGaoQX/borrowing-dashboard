data {
  int<lower=1> N;           // number of observations
  vector[N] y;              // outcome
  vector[N] x;
  vector[N] x_cat;             
  vector[N] z;              // Treatment indicator
  matrix[N, 2] Z;           // Trial/External indicator
}

parameters {
  real mu;
  real<lower=0> tau;
  real theta;
  real beta;
  real gamma;
  real<lower=0> sig;
  vector[2] beta0;
}

model {
  // Priors
  theta ~ normal(0, 1000);
  beta ~ normal(0, 1000);
  gamma ~ normal(0, 1000);
  beta0  ~ normal(mu, tau);
  mu ~ normal(0, 1000);
  tau ~ cauchy(0, 1000);
  sig ~ cauchy(0, 1000);

   for (n in 1:N) {
      target += normal_lpdf(y[n] | Z[n]*beta0 + z[n]*theta + beta*x[n] + gamma*x_cat[n], sig);
    }
}
