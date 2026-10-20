data{
  int N;
  int p;
  real y[N];
  matrix[N, p] X;
}
parameters{
  vector[p] beta;
  real<lower=0> sigma;
}
transformed parameters{
  vector[N] mu = X * beta;
}
model{
  target+=normal_lpdf(y| mu, sigma);
  target+=cauchy_lpdf(sigma|0, 2.5);
  beta[1] ~ normal(0,10);
  for (j in 2:9)
    target+=normal_lpdf(beta[j]|0,2.5);
}
generated quantities{
  real y_rep[N];
  //real y_prior[N];
  //vector[p] beta_prior;
  //vector[N] mu_prior;
  
  //for (j in 1:p){
    //beta_prior[j] = normal_rng(0, 5);
  //}
  
  //mu_prior = X*beta_prior;
  
  for (n in 1:N){
    //y_prior[n] = normal_rng(mu_prior[n], sigma);
    y_rep[n] = normal_rng(mu[n], sigma);
  }
}
