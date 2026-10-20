num <- 'Rand'
folder <- 'Rand-75'
out <- 'Rand-75'
nmodel <- 9

t1e.all <- pow.all <- matrix(0, ncol=nmodel,nrow=200)
mse.all <- matrix(0, ncol=nmodel,nrow=100)
ess.all <-  matrix(0, ncol=nmodel,nrow=76)
logratio.all <- matrix(0, ncol=nmodel,nrow=200)

n.used <- 0

for(i in 1:1000){
  if(file.exists(paste0(folder,'/study_',num,'_',i,'.rda'))){
    load(paste0(folder,'/study_',num,'_',i,'.rda'))
    print(i)
    pow.all <- matrix(unlist(pow),ncol=nmodel)+pow.all
    t1e.all <- matrix(unlist(t1e),ncol=nmodel)+t1e.all
    mse.all <- matrix(unlist(mse),ncol=nmodel)+mse.all
    ess.all <- matrix(unlist(ess),ncol=nmodel)+ess.all
    
    x <- seq(0.45,0.85, len=200)
    # ratio.list <- list()
    for(j in 1:nmodel){
      t1efun <- splinefun(x=seq(0,0.9,len=200), y=t1e[[j]])
      powfun <- splinefun(x=seq(0,0.85,len=200), y=pow[[j]])
      logratio.all[,j] <- logratio.all[,j] + log(powfun(x)) - log(t1efun(x))
    }
    
    
    n.used <- n.used + 1
  }
  
}

pmat <- outer(0:75, seq(0,1,len=100), dbinom, size=75)
ess.x <- lapply(1:nmodel, function(i) ess.all[,i]/n.used)
ess.list <- lapply(ess.x, function(x) as.numeric(x %*% pmat)-75)

mse.list <- lapply(1:nmodel, function(i) mse.all[,i]/n.used)
t1e.list <- lapply(1:nmodel, function(i) t1e.all[,i]/n.used)
pow.list <- lapply(1:nmodel, function(i) pow.all[,i]/n.used)
logratio.list <- lapply(1:nmodel, function(i) logratio.all[,i]/n.used)
save(ess.list, mse.list, t1e.list, pow.list,logratio.list, 
     file=paste0("data/Study_",out,".rda"))







