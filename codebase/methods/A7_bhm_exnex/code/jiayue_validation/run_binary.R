source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))),'common.R'))
n<-c(15,13,12,28,29,29,26,5,2,20);rs<-list(original=c(2,0,1,6,7,3,5,1,0,3),nugget=c(7,0,1,6,7,3,5,1,0,3));mu<- -1.735;musd<-.146^(-.5);nex<- -1.734;nexsd<-.128^(-.5)
for(case in names(rs))for(method in c('EX','EXNEX')){
 cat('START Onco',case,method,format(Sys.time()),'\n');flush.console();onco_fit(rs[[case]],n,if(method=='EX')1 else .5,mu,musd,1,nex,nexsd,file.path(root,'runs/binary_paper',case,method,'OncoBayes2'));cat('DONE Onco',case,method,'\n');flush.console()
}
# Run the package-generated JAGS model, retaining chain identities for valid MCSE/diagnostics.
library(bhmbasket);library(rjags)
for(case in names(rs))for(method in c('EX','EXNEX')){
 dir<-file.path(root,'runs/binary_paper',case,method,'bhmbasket');if(file.exists(file.path(dir,'draws.rds')))next;dir.create(dir,recursive=TRUE,showWarnings=FALSE);cat('START JAGS',case,method,'\n');flush.console()
 pp<-setPriorParametersExNex(c(-1.735,.847),c(.146,.266)^(-.5),1,rep(nex,10),rep(nexsd,10),if(method=='EX')c(1,0,0)else c(.5,0,.5));prep<-getFromNamespace('prepareAnalysis','bhmbasket')('exnex',pp$exnex);file.copy(prep$j_model_file,file.path(dir,'package_model.jags'));dt<-c(prep$j_data,list(r=rs[[case]],n=n));putjson(dt,file.path(dir,'input.json'));set.seed(123)
 jm<-jags.model(file.path(dir,'package_model.jags'),data=dt,n.chains=4,n.adapt=10000,inits=lapply(1:4,function(k)list(.RNG.name='base::Mersenne-Twister',.RNG.seed=123+k)),quiet=TRUE);update(jm,10000,progress.bar='none');sm<-coda.samples(jm,c('p','tau','mu','exch'),n.iter=50000,progress.bar='none');raw<-as_draws_array(sm);saveRDS(raw,file.path(dir,'raw_draws.rds'),compress='xz')
 a<-array(0,c(dim(raw)[1:2],22));for(j in 1:10){a[,,j]<-raw[,,paste0('p[',j,']')];a[,,10+j]<-raw[,,paste0('exch[',j,',1]')]};a[,,21]<-raw[,,'mu[1]'];a[,,22]<-raw[,,'tau[1]'];dimnames(a)<-list(NULL,NULL,c(paste0('p[',1:10,']'),paste0('exprob[',1:10,']'),'mu','tau'));save_draws(as_draws_array(a),dir);putjson(list(note='bhmbasket-generated unmodified JAGS model, direct sampler to retain chains',seed=123,chains=4,adapt=10000,warmup=10000,retained=50000,tau_lower=.001),file.path(dir,'params.json'));cat('DONE JAGS',case,method,'\n');flush.console()
}
# Degenerate configurations, matched smoke model.
r<-c(20,15,25,13);n<-c(80,60,90,30)
for(p in c(1,1e-6,.2))onco_fit(r,n,p,0,2,.5,qlogis(.3),2,file.path(root,'runs/binary_limits',paste0('p',format(p,scientific=FALSE))),seed=20261113,iter=30000)
dir<-file.path(root,'runs/binary_limits/RBesT_MAC');dir.create(dir,recursive=TRUE,showWarnings=FALSE)
if(!file.exists(file.path(dir,'draws.rds'))){set.seed(20261113);fit<-gMAP(cbind(r,n-r)~1|study,data=data.frame(r=r,n=n,study=factor(1:4)),family=binomial,tau.dist='HalfNormal',tau.prior=.5,beta.prior=cbind(0,2),chains=4,iter=30000,warmup=10000,thin=1);a<-fit$draws;v<-paste0('theta[',1:4,']');z<-as_draws_array(plogis(a[,,v,drop=FALSE]));dimnames(z)[[3]]<-paste0('p[',1:4,']');save_draws(z,dir,fit$draws_diag);saveRDS(fit,file.path(dir,'fit.rds'),compress='xz')}
capture.output(sessionInfo(),file=file.path(root,'results/binary_sessionInfo.txt'));cat('BINARY FITS FINISHED\n')
