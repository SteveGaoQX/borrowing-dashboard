data{
  int N;
  int p;
  real y[N];
  matrix[N, p] X;
  real psi;
  real prior_inf_location;
  real prior_inf_sd;
  real prior_noninf_location;
  real prior_noninf_sd;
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
  target+= log_mix(psi,
                   normal_lpdf(beta[1]|
                   prior_noninf_location, prior_noninf_sd),
                   normal_lpdf(beta[1]|prior_inf_location,
                   prior_inf_sd));
  for (j in 2:9)
  target+=normal_lpdf(beta[j]|0,2.5);
}
generated quantities{
  real y_rep[N];
  //real y_prior[N];
  //vector[p] beta_prior;
  //vector[N] mu_prior;
  //int ind;
  
  
  //ind = bernoulli_rng(psi);
  //if (ind==1){
    //beta_prior[1] = normal_rng(0, 10);
  //}
  //if (ind ==0){
    //beta_prior[1] = normal_rng(-3,1);
  //}
  //for (j in 2:p){
    //beta_prior[j] = normal_rng(0, 1);
  //}
  
  //mu_prior = X*beta_prior;
  
  for (n in 1:N){
    //y_prior[n] = normal_rng(mu_prior[n], sigma);
    y_rep[n] = normal_rng(mu[n], sigma);
  }
}
