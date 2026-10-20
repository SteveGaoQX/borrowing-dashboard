functions{
  vector pw_binom(int[] y, int[] trials, vector eta) {
    int N = rows(eta);
    vector[N] ll;
    
      for (n in 1:N) 
        ll[n] = binomial_logit_lpmf(y[n] | trials[n], eta[n]);
   
    return ll;
  }
}
data{
  int N;
  int y[N];
  int trials[N];
  vector[N] weights;
  vector[N] z_x;
  real prior_inf_location;
}
parameters{
  real beta;
  real alpha;
}
transformed parameters{
 vector[N] eta = alpha + z_x * beta;
}
model{
 
  target+=dot_product(weights, pw_binom(y, trials, eta ) );
  target+= normal_lpdf(beta|prior_inf_location, 2.5);  // Gelman's choice
  target+=normal_lpdf(alpha|0,10);
}
generated quantities{
  int y_rep[N];
  
  for (n in 1:N){
    y_rep[n] = binomial_rng(trials[n], inv_logit(eta[n]));
  }
}
