functions{
  vector pw_binom(int[] y, int[] trials, vector eta) {
    int N = rows(eta);
    vector[N] ll;
    //if (link == 1) {  // logit
      for (n in 1:N) 
        ll[n] = binomial_logit_lpmf(y[n] | trials[n], eta[n]);
      // }
    // else if (link <= 5) {  // link = probit, cauchit, log, or cloglog
    //   vector[N] pi = linkinv_binom(eta, link); // may be unstable
    //   for (n in 1:N) ll[n] = binomial_lpmf(y[n] | trials[n], pi[n]) ;
    // }
    // else reject("Invalid link");
    return ll;
  }
  
}

data{
  int N;
  int y[N];
  int trials[N];
  vector[N] weights;
  vector[N] z_x;
  real psi;
  real prior_inf_location;
  real prior_noninf_location;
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
  //target+= cauchy_lpdf(beta|0, 2.5);
  
  target+= log_mix(psi,
                   normal_lpdf(beta|prior_noninf_location, 2.5),
                   normal_lpdf(beta|prior_inf_location, 1));
  // 
    target+=normal_lpdf(alpha|0,10);
}
generated quantities{
  int y_rep[N];
  
  for (n in 1:N){
    y_rep[n] = binomial_rng(trials[n], inv_logit(eta[n]));
  }
}

