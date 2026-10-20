library(parallel)
library(foreach)
library(INLA)
library(StudyPrior)
inla.setOption(num.threads=2)
recalc <- 1:1000

NH <- 50
NN <- 200
NT <- 200

MC.C <- 30

mclapply(mc.cores=MC.C, recalc, function(i){

  print(i)

  set.seed(300*i)
  N <- 5
  n <- rep(NH,N)
  
  z <- rnorm(N, 0.65, 0.1)
  
  x <- mapply(rbinom, size=n, n=1, prob=z)
  
  
  x/n
  Xs <- rbinom(1,100,0.6)
  Ns <- NN
  
  
  
  F.PSP <- binom.PP.EB.Sep(x = x, n=n, X=0:Ns, N=Ns, mix=TRUE)
  F.PEP <- binom.PP.EB(x = x, n=n, X=0:Ns, N=Ns, mix=TRUE)
  F.SGL <- binom.PP.EB(x = sum(x), n=sum(n), X=0:Ns, N=Ns, mix=TRUE)
  
  
  #MAP
  F.MFP <- conj.approx(distr = binom.MAP.FB(x = x, n=n),
                         type = "beta")
  
  F.ROB <- conj.approx(distr = binom.MAP.FB(x = x, n=n),
                       type = "beta",
                       robust = 0.1)
  
  
  #PP FB
  F.PFP <- binom.PP.FB( x = x, n=n, mixture.size = 1000, d.prior.cor = 0, mix=TRUE)
  F.COR <- binom.PP.FB( x = x, n=n, mixture.size = 1000, d.prior.cor = 0.5, mix=TRUE)
  F.SUM <- binom.PP.FB(x = sum(x), n=sum(n), mixture.size = 1000, d.prior.cor = 0, mix=TRUE)
  
  #No Historical
  F.FX0 <- binom.PP.FIX(x = x, n=n, d=0, mix=TRUE)
  
  save(F.PSP,F.PEP,F.SGL,F.MFP,F.ROB,F.PFP,F.COR,F.SUM,F.FX0, n,x,
       file=paste0("Rand-5/models_",i,".rda"))
}
)




####################################################



calc1 <- function(i){
  CORES <- 1
  print(i)
  try({
    load(file=paste0("Rand-5/models_",i,".rda"))

    Ns <-NN

    
    
    posteriors <-
    lapply(list(F.PSP,F.PEP,F.SGL,F.MFP,F.ROB,F.PFP,F.COR,F.SUM,F.FX0),
           function(pr){
             
             if(length(pr)==Ns+1){ # if the prior already includes x
               lapply(0:Ns, function(x) posterior.mixture.prior(xs=x, ns=Ns, mixture.prior = pr[[x+1]]))
               
             } else if(length(pr)==1){ #if the prior doesn't include x
               lapply(0:Ns, function(x) posterior.mixture.prior(xs=x, ns=Ns, mixture.prior = pr))
             }
           }
    )

    
    ess <- lapply(posteriors, function(pr) sapply(pr, ess.mixture.prior))

    
    mse <- lapply(posteriors,
      function(pr) calc.MSE.mean(posterior=pr, prob.range=c(0,1), length = 100, mc.cores=CORES, n.binom=Ns))

    

    
    do.sigmat <- function(pr) sig.matrix(posterior = pr, n.control=Ns, n.treatment = NT,
                                         check.xt=00:NT, check.xs=0:Ns,
                                         level=0.975, mc.cores=CORES )

    SIGMAT <- lapply(posteriors, do.sigmat)



    pow <- mclapply(SIGMAT,
                    function(S) calc.power(sig.mat=S, n.binom.control = Ns,  n.binom.treatment = NT,
                                           prob.range = c(0,0.85), length =200, treatment.difference=0.12),
                    mc.cores=CORES)

    t1e <- mclapply(SIGMAT,
                    function(S) calc.power(sig.mat=S, n.binom.control = Ns,  n.binom.treatment = NT,
                                           prob.range = c(0,0.9), length = 200, treatment.difference = 0),
                    mc.cores=CORES)


    n.fix <- n
    x.fix <- x
    save(n.fix, x.fix,  ess, t1e, pow, mse, SIGMAT,  file=paste0("Rand-5/study_Rand_",i,".rda"))
  })
}


mclapply(recalc, calc1, mc.cores = MC.C)


