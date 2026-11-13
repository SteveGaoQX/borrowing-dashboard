aa<-commandArgs(FALSE);script<-normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)]));code_root<-normalizePath(dirname(script));method_root<-normalizePath(file.path(code_root,'../..'));root<-Sys.getenv('A7_VALIDATION_WORKDIR',unset=file.path(method_root,'runs/_replay'));dir.create(root,recursive=TRUE,showWarnings=FALSE);root<-normalizePath(root)
lib<-Sys.getenv('A7_VALIDATION_LIB',unset='');if(nzchar(lib)).libPaths(c(strsplit(lib,.Platform$path.sep,fixed=TRUE)[[1]],.libPaths()))
suppressPackageStartupMessages({library(RBesT);library(OncoBayes2);library(posterior);library(jsonlite)})
options(mc.cores=2)
putjson<-function(x,p)write_json(x,p,auto_unbox=TRUE,pretty=TRUE,digits=16)
save_draws<-function(a,dir,diag=NULL){
 dir.create(dir,recursive=TRUE,showWarnings=FALSE);saveRDS(a,file.path(dir,'draws.rds'),compress='xz');s<-as.data.frame(summarise_draws(a,mean,sd,median,~quantile(.x,c(.025,.975)),mcse_mean,mcse_sd,~mcse_quantile(.x,probs=.5),ess_bulk,ess_tail,rhat));write.csv(s,file.path(dir,'summary.csv'),row.names=FALSE)
 if(!is.null(diag)){saveRDS(diag,file.path(dir,'sampler_diagnostics.rds'));dg<-list(divergences=sum(diag[,,'divergent__']),max_treedepth=max(diag[,,'treedepth__']),max_rhat=max(s$rhat,na.rm=TRUE),min_bulk_ess=min(s$ess_bulk,na.rm=TRUE));putjson(dg,file.path(dir,'diagnostics.json'))}
 invisible(s)
}
onco_fit<-function(r,n,p,mu,mu_sd,tau_sd,nex,nex_sd,dir,seed=123,iter=50000){
 fp<-file.path(dir,'draws.rds');if(file.exists(fp))return(readRDS(fp));dir.create(dir,recursive=TRUE,showWarnings=FALSE)
 d<-data.frame(group_id=factor(seq_along(r)),r=r,n=n,dose=1);set.seed(seed)
 fit<-blrm_exnex(cbind(r,n-r)~1+I(log(dose))|0|group_id,data=d,
 prior_EX_mu_comp=list(mixmvnorm(c(1,mu,0,diag(c(mu_sd^2,1))))),prior_EX_tau_comp=list(mixmvnorm(c(1,0,0,diag(c(tau_sd^2,.25^2))))),prior_EX_prob_comp=matrix(rep(p,length.out=length(r)),ncol=1),prior_NEX_mu_comp=list(mixmvnorm(c(1,nex,0,diag(c(nex_sd^2,1))))),prior_is_EXNEX_comp=TRUE,prior_tau_dist=2,iter=iter,warmup=iter/2,chains=4,cores=2,init=.5,save_warmup=FALSE,control=list(adapt_delta=.999,max_treedepth=15))
 saveRDS(list(draws=fit$draws,diag=fit$draws_diag,standata=fit$standata),file.path(dir,'raw_selected_fit.rds'),compress='xz');a<-array(0,c(dim(fit$draws)[1:2],length(r)*2+2));nam<-c(paste0('p[',seq_along(r),']'),paste0('exprob[',seq_along(r),']'),'mu','tau')
 for(j in seq_along(r)){a[,,j]<-plogis(fit$draws[,,sprintf('beta_group[%d,I(log(dose)),intercept]',j)]);pr<-rep(p,length.out=length(r))[j];th<-fit$draws[,,sprintf('beta_group[%d,I(log(dose)),intercept]',j)];a[,,length(r)+j]<-if(pr==1)1 else if(pr==0)0 else plogis(qlogis(pr)+dnorm(th,fit$draws[,,'mu_log_beta[I(log(dose)),intercept]'],fit$draws[,,'tau_log_beta[1,I(log(dose)),intercept]'],log=TRUE)-dnorm(th,nex,nex_sd,log=TRUE))}
 a[,,length(r)*2+1]<-fit$draws[,,'mu_log_beta[I(log(dose)),intercept]'];a[,,length(r)*2+2]<-fit$draws[,,'tau_log_beta[1,I(log(dose)),intercept]'];dimnames(a)<-list(NULL,NULL,nam);a<-as_draws_array(a);save_draws(a,dir,fit$draws_diag);saveRDS(fit$standata,file.path(dir,'standata.rds'));putjson(list(r=r,n=n,p_EX=p,mu=mu,mu_sd=mu_sd,tau_sd=tau_sd,NEX_mean=nex,NEX_sd=nex_sd,seed=seed,iter=iter,warmup=iter/2,chains=4,adapt_delta=.999),file.path(dir,'params.json'));rm(fit);gc();a
}

configured_cmdstan<-function(){x<-Sys.getenv('T3_CMDSTAN',unset='');if(nzchar(x))return(normalizePath(x));cmdstanr::cmdstan_path()}
