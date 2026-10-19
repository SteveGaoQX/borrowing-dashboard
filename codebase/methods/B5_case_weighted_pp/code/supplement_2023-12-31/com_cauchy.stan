data {
  int<lower=0> N;
  array[N] int <lower=0, upper=1> trt;
  array[N] int <lower=0, upper=1> E; // external data source indicator
  array[N] real X1; // age
  array[N] real X2; // sex
  array[N] real offsetNew;
  array[N] int<lower=0> nu;
  array[N] real int_d_1;
  array[N] real int_d_2;
  array[N] real a0;
}
parameters {
  real beta1;
  real beta2;
  real int1;
  //// Optional: Reduce to regular exponential
  real int2;
  real gamma;
  real delta; // drift
  real<lower=0> delta_sig;
}
transformed parameters  {
  array[N] real lp;
  array[N] real <lower=0> mu;
  for (i in 1:N) {
    lp[i] = int1 * int_d_1[i] + int2 * int_d_2[i] + beta1 * X1[i] + beta2 * X2[i] + gamma * trt[i] + delta * E[i] + offsetNew[i]; // linear predictor
    mu[i] = exp(lp[i]); // mean
  }
}
model {
  //// Old Version - Vectorized 
  // gamma ~ normal(0, 100);
  // delta ~ normal(0, delta_sig);
  // delta_sig ~ cauchy(0, 0.3);
  // nu ~ poisson(mu);

  //// New Version - Loop
  // target += normal_lpdf(gamma | 0, 100);
  target += normal_lpdf(delta | 0, delta_sig);
  target += cauchy_lpdf(delta_sig | 0, 0.3);
  for(i in 1:N) {
    target += poisson_lpmf(nu[i] | mu[i]); 
  }
}
