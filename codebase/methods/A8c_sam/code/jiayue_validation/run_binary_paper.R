source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))),'common.R'))
d<-run_dir('4_binary_Table1');set.seed(20261113);writeLines('20261113',file.path(d,'seed'));pr<-read.csv(file.path(code_root,'reference/paper_table1_case1.csv'));ip<-mixbeta(c(1,121,181));nf<-mixbeta(c(1,1,1));put(list(historical_x=120,historical_n=300,n=150,n_t=300,scenarios=pr),file.path(d,'input.json'));put(list(delta=.1,target=.05,method='LRT',theta_h='informative posterior mean 121/302',package='SAMprior3.0.0',OC='analytic exact enumeration',paper_replicates=2000),file.path(d,'params.json'));cal<-list();res<-list()
for(m in c('SAM','NP','rMAP')){
 cat('CALIBRATE',m,format(Sys.time()),'\n');flush.console();f<-file.path(d,paste0('calibration_',m,'.rds'));if(file.exists(f))cc<-readRDS(f) else{cc<-calibrate_cutoff_bin_2arm(ip,nf,n.t=300,n=150,theta=.4,theta.t=.4,delta=.1,method=m,rel.tol=1e-7);saveRDS(cc,f)};cal[[m]]<-cc
 cat('EVALUATE',m,'cutoff',cc$cutoff,'\n');flush.console();res[[m]]<-eval_oc_bin_2arm(ip,nf,theta=pr$theta,theta.t=pr$theta_t,n.t=300,n=150,delta=.1,method=m,cutoff=cc$cutoff)
 write.csv(res[[m]],file.path(d,paste0('OC_',m,'.csv')),row.names=FALSE)
}
put(cal,file.path(d,'calibrations.json'));rr<-do.call(rbind,res);write.csv(rr,file.path(d,'actual.csv'),row.names=FALSE);put(rr,file.path(d,'actual.json'));put(pr,file.path(d,'expected.json'));cat('BINARY ANALYTIC FINISHED\n')
