data{
  int N;
  int y[N];
  row_vector[2] x[N];
  real prior_weaklyinf_location;
  real prior_weaklyinf_sd;
}
parameters{
  vector[2] beta;
  real alpha;
}
// transformed parameters{
//   vector[N] eta = alpha + x* beta;
// }
model{
  
  for (n in 1:N){
    y[n]~bernoulli(inv_logit(alpha+x[n]*beta));
  }
  //target+=bernoulli_logit_lpmf(y|eta);
  target+= normal_lpdf(beta[1]|prior_weaklyinf_location,
                                           prior_weaklyinf_sd);  
  //      Gelman's choice
  target+= normal_lpdf(beta[2]|prior_weaklyinf_location, 
                                           prior_weaklyinf_sd);
  target+=normal_lpdf(alpha|0,10);
}
