source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))),'common.R'))
library(rjags);library(hdbayes);library(historicalborrow)
# Local serialization repair only: length-one Stan vector hyperparameters must be JSON arrays.
hd_fixed<-hdbayes::glm.bhm; bb<-as.list(body(hd_fixed));bb<-append(bb,list(quote(for(nm in c('meta_mean_mean','meta_mean_sd','meta_sd_mean','meta_sd_sd'))standat[[nm]]<-as.array(standat[[nm]]))),after=2);body(hd_fixed)<-as.call(bb)
sdk<-'/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk';if(dir.exists(sdk))Sys.setenv(SDKROOT=sdk)
cmd<-configured_cmdstan();Sys.setenv(CMDSTAN=cmd,CMDSTAN_INSTALL='');cmdstanr::set_cmdstan_path(cmd)
# Keep posterior result definitions explicit before fitting; no platform defaults changed.
protocol<-list(seed=20261113,scenarios=c('agreement','conflict'),studies=4,n_per_study=30,mu_prior=c(0,5),tau_prior='HalfNormal(1); historicalborrow half-t(df=1e6) approximates it',gMAP='known sigma=1',hdbayes='unknown variance phi_j ~ HalfNormal(5); sigma_j=sqrt(phi_j)',historicalborrow='unknown sigma_j ~ Uniform(0,5); native intercept-only interface fails, local zero-column repair required',chains=4,retained=12000,comparison='Each implementation checked against its own explicitly matched reference; native models differ and are not forced equal')
putjson(protocol,file.path(root,'results/continuous_protocol.json'))
refdir<-file.path(root,'reference/continuous');dir.create(refdir,recursive=TRUE,showWarnings=FALSE)
file.copy(system.file('bin/stan/glm_bhm.stan',package='hdbayes'),file.path(refdir,'hdbayes_glm_bhm.stan'),overwrite=TRUE)
file.copy(system.file('jags/hierarchical_nobeta.jags',package='historicalborrow'),file.path(refdir,'historicalborrow_original.jags'),overwrite=TRUE)
capture.output(historicalborrow::hb_mcmc_hierarchical,file=file.path(refdir,'historicalborrow_hb_mcmc_hierarchical.R'))
for(case in c('agreement','conflict')){
 d<-file.path(root,'runs/continuous',case);dir.create(d,recursive=TRUE,showWarnings=FALSE);set.seed(20261113)
 means<-if(case=='agreement')c(0,.2,-.2,.1)else c(0,.2,-.2,1.5)
 dat<-data.frame(study=rep(1:4,each=30),patient=1:120,group=0,response=unlist(lapply(means,function(mu)rnorm(30,mu,1))))
 write.csv(dat,file.path(d,'patients.csv'),row.names=FALSE);agg<-aggregate(response~study,dat,mean);names(agg)[2]<-'y';agg$se<-1/sqrt(30);agg$n<-30;agg$study<-factor(agg$study)
 write.csv(agg,file.path(d,'summaries.csv'),row.names=FALSE)
 # RBesT public gMAP on mean and known sampling SE.
 rd<-file.path(d,'RBesT');dir.create(rd,showWarnings=FALSE)
 if(!file.exists(file.path(rd,'draws.rds'))){cat('START gMAP',case,'\n');flush.console();set.seed(20261113);f<-gMAP(cbind(y,se)~1|study,data=agg,family=gaussian,weight=n,beta.prior=cbind(0,5),tau.dist='HalfNormal',tau.prior=1,chains=4,iter=16000,warmup=4000,thin=1);a<-f$draws[,,paste0('theta[',1:4,']'),drop=FALSE];dimnames(a)[[3]]<-paste0('theta[',1:4,']');save_draws(as_draws_array(a),rd,f$draws_diag);saveRDS(f,file.path(rd,'fit.rds'),compress='xz')}
 # hdbayes public normal BHM; current study first in its data.list.
 hd<-file.path(d,'hdbayes');dir.create(hd,showWarnings=FALSE)
 if(!file.exists(file.path(hd,'draws.rds'))){cat('START hdbayes',case,'\n');flush.console();lst<-lapply(c(4,1,2,3),function(j)data.frame(y=dat$response[dat$study==j]));f<-hd_fixed(y~1,gaussian(),lst,meta.mean.mean=0,meta.mean.sd=5,meta.sd.mean=0,meta.sd.sd=1,disp.mean=0,disp.sd=5,chains=4,parallel_chains=2,iter_warmup=4000,iter_sampling=12000,seed=20261113,adapt_delta=.999999,max_treedepth=18,sig_figs=18,refresh=2000,output_dir=hd);saveRDS(f,file.path(hd,'raw_draws.rds'),compress='xz');a<-as_draws_array(f);vn<-c('(Intercept)_hist_1','(Intercept)_hist_2','(Intercept)_hist_3','(Intercept)');z<-a[,,vn,drop=FALSE];dimnames(z)[[3]]<-paste0('theta[',1:4,']');save_draws(as_draws_array(z),hd);putjson(attr(f,'data'),file.path(hd,'stan_input.json'))}
 # Original historicalborrow call is attempted and its actual zero-column error retained.
 err<-tryCatch({set.seed(20261113);hb_mcmc_hierarchical(dat,covariates=character(),s_mu=5,s_sigma=5,s_tau=1,d_tau=1e6,n_chains=2,n_adapt=100,n_warmup=100,n_iterations=100);'NO ERROR'},error=function(e)conditionMessage(e));writeLines(err,file.path(d,'historicalborrow_native_intercept_error.txt'))
 # Matched JAGS references. HB repair removes only zero-column delta terms; all other priors preserved.
 for(type in c('known_sigma_reference','hdbayes_reference','historicalborrow_zero_column_repair')){
  od<-file.path(d,type);if(file.exists(file.path(od,'draws.rds')))next;dir.create(od,showWarnings=FALSE)
  known<-type=='known_sigma_reference';hb<-type=='historicalborrow_zero_column_repair'
  sig<-if(known)'sigma[j] <- 1; prec[j] <- 1'else if(hb)'sigma[j] ~ dunif(0,5); prec[j] <- pow(sigma[j],-2)'else'phi[j] ~ dnorm(0,0.04)T(0,); prec[j] <- 1/phi[j]'
  tp<-if(hb)'tau ~ dt(0,1,1000000)T(0,)'else'tau ~ dnorm(0,1)T(0,)'
  model<-paste0('model{for(i in 1:N){y[i] ~ dnorm(theta[study[i]],prec[study[i]])} for(j in 1:4){theta[j] ~ dnorm(mu,pow(tau,-2));',sig,'} mu ~ dnorm(0,0.04);',tp,'}')
  writeLines(model,file.path(od,'model.jags'));set.seed(20261113);jm<-jags.model(file.path(od,'model.jags'),data=list(N=nrow(dat),y=dat$response,study=dat$study),n.chains=4,n.adapt=4000,inits=lapply(1:4,function(k)list(.RNG.name='base::Mersenne-Twister',.RNG.seed=20261113+k)),quiet=TRUE);update(jm,4000,progress.bar='none');sm<-coda.samples(jm,c('theta','mu','tau'),n.iter=20000,progress.bar='none');save_draws(as_draws_array(sm),od);cat('DONE',case,type,'\n');flush.console()
 }
}
capture.output(sessionInfo(),file=file.path(root,'results/continuous_sessionInfo.txt'));cat('CONTINUOUS FITS FINISHED\n')
