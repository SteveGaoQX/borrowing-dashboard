library(cppborrowpaper)
normal_original <- cpp_normal_posterior
cpp_normal_posterior <- function(...) normal_original(...,form="derived")
simulate_original <- cpp_simulate
cpp_simulate <- function(...) simulate_original(...,posterior_form="derived")
near <- function(x,y,tol=1e-8) stopifnot(max(abs(x-y))<tol)
bad <- function(x) stopifnot(inherits(try(force(x),silent=TRUE),"try-error"))

# Strong imbalance: reverse integration is an independent coordinate system.
T <- cpp_binary_posterior(5000,10000)
R <- cpp_binary_posterior(1,2)
oracle <- integrate(function(u) {
  t <- qbeta(u,T$shape1,T$shape2)
  pbeta(pmin(t/.8,1),R$shape1,R$shape2)-pbeta(pmin(t/1.25,1),R$shape1,R$shape2)
},0,1,rel.tol=1e-10)$value
near(cpp_bbi_binary(T,R),oracle)
stopifnot(abs(cpp_bbi_binary(T,R,engine="quadrature")-oracle)>1e-4)

# Enumerate every Bernoulli sequence for n=4; verify the exact median independently.
states <- as.matrix(expand.grid(rep(list(0:1),4)))
exact <- cpp_calibrate_binary_exact(5,10,4,.5,.9)
for(p in c(.5,.9)) {
  S <- 10^.25*abs(.5-rowMeans(states))
  mass <- apply(states,1,function(x)prod(ifelse(x==1,p,1-p)))
  values <- sort(unique(S))
  med <- values[which(vapply(values,function(s)sum(mass[S<=s+1e-14]),numeric(1))>=.5)[1]]
  actual <- if(p==.5)exact$s_congruent else exact$s_conflict
  near(actual,med,1e-12)
}
near(cpp_weight(c(exact$s_congruent,exact$s_conflict),exact$a,exact$b),c(.99,.001),1e-12)
# Identical/zero-median calibration targets must fail rather than silently change the curve.
bad(cpp_calibrate_binary_exact(5,10,10,.5,.5))
bad(cpp_calibrate_binary_exact(0,10,10,0,.5))
cat("Deep regression checks passed.\n")

# Literal paper binary anchors must fail; explicit ratios have no hidden defaults.
bad(cpp_calibrate_binary_rr(300,600,300,0,.223))
bad(cpp_calibrate_binary_rr(540,600,300,1,exp(.223)))
stopifnot(identical(formals(cpp_calibrate_binary_rr)$r_congruent, quote(expr=)))
# Regression for quantile-integral failure, checked in independent density coordinates.
T <- list(shape1=166,shape2=136)
R <- list(shape1=607.81812815376,shape2=641.074626722021)
near(cpp_bbi_binary(T,R),0.960074612931249,1e-9)
