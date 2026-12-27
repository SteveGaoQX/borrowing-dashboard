library(cppborrowpaper)
normal_original <- cpp_normal_posterior
cpp_normal_posterior <- function(...) normal_original(...,form="derived")
simulate_original <- cpp_simulate
cpp_simulate <- function(...) simulate_original(...,posterior_form="derived")
# Ordinary n=120 simulated data exposed a quantile-integral convergence error.
T <- list(location=0.157310348104497,scale=0.0478470217712407,df=119)
R <- list(location=0.0141678687965106,scale=0.0395857856262262,df=119)
# Independent integration over TEST density, reversing inequalities.
f <- function(z) dt(z,T$df)*
  (pt((T$location+T$scale*z+.223-R$location)/R$scale,R$df)-
   pt((T$location+T$scale*z-.223-R$location)/R$scale,R$df))
oracle <- integrate(f,-Inf,Inf,rel.tol=1e-11)$value
stopifnot(abs(cpp_bbi_normal(T,R)-oracle)<1e-9)
stopifnot(abs(cpp_bbi_normal(T,R,engine='quadrature',nodes=512)-oracle)<1e-6)
