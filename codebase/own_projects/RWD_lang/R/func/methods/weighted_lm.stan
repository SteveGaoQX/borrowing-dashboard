data{
  int<lower=1> N;
  vector[N] y;
  vector[N] x;
  vector[N] x_cat;
  vector[N] z;
  vector<lower = 0, upper = 1>[N]  w;
}
parameters {
  real theta; 
  real beta;
  real beta0;
  real gamma;
  real<lower = 0> sig;
}
model {
  theta ~ normal(0, 1000);
  beta ~ normal(0, 1000);
  gamma ~ normal(0, 1000);
  beta0 ~ normal(0, 1000);
  sig ~ cauchy(0, 1000);
  for (n in 1:N)  target += w[n] * normal_lpdf(y[n] | beta0 + theta*z[n] + beta*x[n] + gamma*x_cat[n], sig);
    }
