library(cppborrowpaper)
normal_original <- cpp_normal_posterior
cpp_normal_posterior <- function(...) normal_original(...,form="derived")
simulate_original <- cpp_simulate
cpp_simulate <- function(...) simulate_original(...,posterior_form="derived")
close <- function(x,y,tol=1e-8) stopifnot(max(abs(x-y))<tol)
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))

# KS ties, binary closed form, and comparison against an independent ECDF calculation.
h <- c(0,0,1,1,1); y <- c(0,1,1,1)
close(cpp_ks(h,y,FALSE),abs(mean(h)-mean(y)))
set.seed(9); h <- rnorm(51); y <- rnorm(37,.2)
z <- sort(unique(c(h,y)))
close(cpp_ks(h,y,FALSE),max(abs(ecdf(h)(z)-ecdf(y)(z))))
close(cpp_weight(c(0,Inf),2,3),c(1,0))
stopifnot(all(diff(cpp_weight(seq(.01,3,.01),2,3))<0))
ab <- cpp_anchors(.2,.8)
close(cpp_weight(c(.2,.8),ab$a,ab$b),c(.99,.001))
bad(cpp_anchors(0,.5)); bad(cpp_anchors(.5,.4)); bad(cpp_weight(-1,1,2))

# Beta posterior is independently checked against a normalized likelihood product.
bp <- cpp_binary_posterior(20,40,60,100,.5)
close(c(bp$shape1,bp$shape2),c(51,41))
close(cpp_binary_posterior(20,40,60,100,0)$mean,.5)
delta <- .37; x <- 3; n <- 9; x0 <- 7; m <- 15
p <- cpp_binary_posterior(x,n,x0,m,delta)
kernel <- function(z) z^x*(1-z)^(n-x)*(z^x0*(1-z)^(m-x0))^delta
Z <- integrate(kernel,0,1,rel.tol=1e-11)$value
grid <- seq(.1,.9,.1)
close(kernel(grid)/Z,dbeta(grid,p$shape1,p$shape2),1e-7)
bad(cpp_binary_posterior(5,4)); bad(cpp_binary_posterior(1,2,delta=1.1))

# Normal posterior: delta=0 reduces to the standard Student t, delta=1 to pooling.
set.seed(14); hist <- rnorm(21,.4,.6); cur <- rnorm(17,0,.5)
p0 <- cpp_normal_posterior(cur,hist,0)
close(c(p0$location,p0$scale,p0$df),c(mean(cur),sd(cur)/sqrt(length(cur)),length(cur)-1))
p1 <- cpp_normal_posterior(cur,hist,1); pooled <- cpp_normal_posterior(c(cur,hist))
close(c(p1$location,p1$scale,p1$df),c(pooled$location,pooled$scale,pooled$df))

# Numerically integrate the original normal likelihood and 1/v prior over variance.
# Compare ratios, so no analytical normalizing constant is inserted into this check.
dd <- .43; pp <- cpp_normal_posterior(cur,hist,dd)
logjoint <- function(mu,lv) {
  v <- exp(lv)
  sum(dnorm(cur,mu,sqrt(v),log=TRUE))+
    dd*sum(dnorm(hist,mu,sqrt(v),log=TRUE)) # prior 1/v cancels Jacobian dv=v dlog(v)
}
center <- logjoint(pp$location,log(var(cur)))
mar <- function(mu) integrate(function(lv)vapply(lv,function(v)
  exp(logjoint(mu,v)-center),numeric(1)),-18,12,rel.tol=1e-9)$value
mus <- pp$location+c(-.1,0,.15)
numerical <- vapply(mus,mar,numeric(1))
theoretical <- dt((mus-pp$location)/pp$scale,pp$df)/pp$scale
close(numerical/numerical[2],theoretical/theoretical[2],1e-7)

# Independent quadrature and Monte Carlo BBI checks; assess numerical, not paper, fidelity.
T <- cpp_binary_posterior(35,70); R <- cpp_binary_posterior(41,80,60,100,.4)
b <- cpp_bbi_binary(T,R,nodes=192,engine="quadrature")
close(b,cpp_bbi_binary(T,R,engine="adaptive"),2e-5)
set.seed(50); draws <- rbeta(200000,T$shape1,T$shape2)/rbeta(200000,R$shape1,R$shape2)
stopifnot(abs(mean(draws>.8 & draws<1.25)-b)<.005)
Tn <- cpp_normal_posterior(cur); Rn <- cpp_normal_posterior(hist)
b <- cpp_bbi_normal(Tn,Rn,nodes=192,engine="quadrature")
close(b,cpp_bbi_normal(Tn,Rn,engine="adaptive"),2e-5)
set.seed(51)
draws <- Tn$location+Tn$scale*rt(200000,Tn$df)-Rn$location-Rn$scale*rt(200000,Rn$df)
stopifnot(abs(mean(draws>-.223 & draws<.223)-b)<.005)

# Simulation's batched integrator agrees with the public scalar implementation.
batch <- getFromNamespace(".bbi_batch","cppborrowpaper")
Ts <- rbind(c(T$shape1,T$shape2),c(3,80),c(90,2))
Rs <- rbind(c(R$shape1,R$shape2),c(4,71),c(75,3))
scalar <- vapply(1:3,function(i)cpp_bbi_binary(
  list(shape1=Ts[i,1],shape2=Ts[i,2]),list(shape1=Rs[i,1],shape2=Rs[i,2]),nodes=192,engine="quadrature"),numeric(1))
close(batch(Ts,Rs,"binary",c(.8,1.25),192),scalar)
Ts <- rbind(c(0,.04,39),c(.2,.1,20),c(-.2,.05,80))
Rs <- rbind(c(.1,.05,50),c(0,.08,100),c(.1,.03,99))
scalar <- vapply(1:3,function(i)cpp_bbi_normal(
  list(location=Ts[i,1],scale=Ts[i,2],df=Ts[i,3]),
  list(location=Rs[i,1],scale=Rs[i,2],df=Rs[i,3]),nodes=192,engine="quadrature"),numeric(1))
close(batch(Ts,Rs,"normal",c(-.223,.223),192),scalar)

# Sequential design: reproducibility, no RNG leakage, total/per-arm accounting.
set.seed(88); state <- .Random.seed
sim <- cpp_simulate("binary","CPP",.5,.5,.5,600,calibration=list(a=5,b=8),trials=50,seed=52,nodes=48)
stopifnot(identical(state,.Random.seed),all(sim$trials$n_total==2*sim$trials$n_per_arm),
          all(sim$trials$n_per_arm %in% c(300,600,900)))
sim2 <- cpp_simulate("binary","CPP",.5,.5,.5,600,calibration=list(a=5,b=8),trials=50,seed=52,nodes=48)
stopifnot(identical(sim$trials,sim2$trials))
immediate <- cpp_simulate("normal","CPP",0,0,0,300,calibration=list(a=5,b=8),trials=30,seed=53,
                         futility=0,success=.00001,nodes=48)
stopifnot(all(immediate$trials$similarity),all(immediate$trials$n_per_arm==40))
bad(cpp_simulate("normal","CPP",0,0,0,300,trials=10))
cat("All scientific and sequential-design checks passed. This is not paper reproduction certification.\n")
