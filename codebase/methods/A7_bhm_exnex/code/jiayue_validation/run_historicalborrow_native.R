source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))),'common.R'))
library(historicalborrow)
for(case in c('agreement','conflict')){
 d<-file.path(root,'runs/continuous',case);out<-file.path(d,'historicalborrow_native');dir.create(out,showWarnings=FALSE);if(file.exists(file.path(out,'draws.rds')))next
 dat<-read.csv(file.path(d,'patients.csv'));dat<-rbind(dat,data.frame(study=4,patient=121,group=1,response=NA_real_));write.csv(dat,file.path(out,'input_with_unobserved_auxiliary.csv'),row.names=FALSE)
 # One entirely unobserved auxiliary group creates a nonempty design matrix. It contributes no observed likelihood.
 # Marginalizing its missing response and independent proper delta prior leaves the control-data posterior unchanged.
 set.seed(20261113);warnings<-character();f<-withCallingHandlers(hb_mcmc_hierarchical(dat,covariates=character(),s_mu=5,s_sigma=5,s_tau=1,d_tau=1e6,s_delta=30,n_chains=4,n_adapt=4000,n_warmup=4000,n_iterations=20000),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')});writeLines(warnings,file.path(out,'warnings.txt'));saveRDS(f,file.path(out,'native_raw_draws.rds'),compress='xz');a<-as_draws_array(as_draws_df(f));a<-a[,,paste0('alpha[',1:4,']'),drop=FALSE];dimnames(a)[[3]]<-paste0('theta[',1:4,']');save_draws(as_draws_array(a),out);cat('DONE native historicalborrow',case,'\n');flush.console()
}
