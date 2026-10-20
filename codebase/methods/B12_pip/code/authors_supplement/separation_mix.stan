data{
  int N;
  int y[N];
  row_vector[2] x[N];
  real prior_inf_location;
  real prior_noninf_location;
  real prior_inf_sd;
  real prior_noninf_sd;
  real psi;
}
parameters{
  vector[2] beta;
  real alpha;
}
// transformed parameters{
//   vector[N] eta = alpha + x* beta;
// }
model{
  
  //target+=bernoulli_logit_lpmf(y|eta);
  for (n in 1:N){
    y[n]~bernoulli(inv_logit(alpha+x[n]*beta));
  }
  target+= log_mix(psi,
                   normal_lpdf(beta[1]|prior_noninf_location, 
                                                  prior_noninf_sd),
                   normal_lpdf(beta[1]|prior_inf_location, prior_inf_sd));
  target+= log_mix(psi,
                   normal_lpdf(beta[2]|prior_noninf_location, 
                                                  prior_noninf_sd),
                   normal_lpdf(beta[2]|prior_inf_location, prior_inf_sd));                 
  target+=normal_lpdf(alpha|0,10);
}
