args<-commandArgs(TRUE)
if(!length(args)||!args[1]%in%c('check','printed','plan-b','derived')) stop('Usage: Rscript runs/run.R check | printed NEW_OUTPUT | plan-b NEW_OUTPUT | derived NEW_OUTPUT')
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
method<-normalizePath(file.path(dirname(script),'..'));pkg<-file.path(method,'code/cppborrowpaper')
for(f in c('core.R','calibration_exact.R','calibration_rr.R','simulation.R'))source(file.path(pkg,'R',f))
near<-function(x,y,tol=1e-10)stopifnot(max(abs(x-y))<tol)
check<-function(){
 for(f in list.files(file.path(pkg,'tests'),full.names=TRUE)){
  lines<-readLines(f);lines<-lines[!grepl('^library\\(cppborrowpaper\\)',lines)]
  lines<-gsub('getFromNamespace(".bbi_batch","cppborrowpaper")','.bbi_batch',lines,fixed=TRUE)
  lines<-gsub("getFromNamespace('.normal_parameters','cppborrowpaper')",'.normal_parameters',lines,fixed=TRUE)
  eval(parse(text=lines),envir=new.env(parent=globalenv()))
 }
 cat('Source checks passed.\n')
}
if(args[1]=='check'){check();quit(status=0)}
if(length(args)!=2)stop('Provide a new empty output directory')
out<-args[2];if(dir.exists(out)&&length(list.files(out,all.files=TRUE,no..=TRUE)))stop('Output must be empty')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write<-function(x,f)write.csv(x,file.path(out,f),row.names=FALSE,na='NA')
target<-read.csv(file.path(pkg,'inst/extdata/paper_targets.csv'))
if(args[1]=='printed'){
 selected<-target[target$table==2,];groups<-unique(selected[c('table','mu0','m','sd0')]);audits<-list();examples<-list();altrows<-list();oldcal<-read.csv(file.path(method,'runs/normal_calibration.csv'))
 for(g in seq_len(nrow(groups))){
  r<-groups[g,];s<-match(r$mu0,c(0,-.5,-.3,.3,.5));a<-c(15.78,13.83,15.92,15.92,15.92)[s];b<-c(6.18,5.59,6.22,6.22,6.22)[s]
  seed<-27122700+g;B<-10000L;n<-40L;set.seed(seed);dfs<-deltas<-scales<-df_alt<-numeric(B);ac<-oldcal[oldcal$group==g,]
  for(i in seq_len(B)){
   h<-rnorm(r$m,r$mu0,r$sd0);y<-rnorm(n,0,.5);d<-cpp_weight(cpp_ks(h,y),a,b)
   df_alt[i]<-cpp_normal_posterior(y,h,cpp_weight(cpp_ks(h,y),ac$a,ac$b),form='printed')$df
   pp<-cpp_normal_posterior(y,h,d,form='printed');deltas[i]<-d;dfs[i]<-pp$df;scales[i]<-pp$scale
   if(i==1)examples[[g]]<-data.frame(group=g,seed=seed,trial=i,n=n,m=r$m,current_mean=mean(y),historical_mean=mean(h),current_variance=var(y),historical_variance=var(h),S=cpp_ks(h,y),a=a,b=b,delta=d,location=pp$location,scale=pp$scale,df=pp$df,valid=pp$valid)
  }
  invalid<-sum(dfs<=0|!is.finite(dfs)|!is.finite(scales)|scales<=0)
  audits[[g]]<-data.frame(group=g,table=r$table,mu0=r$mu0,m=r$m,sd0=r$sd0,n_first=40,trials=B,seed=seed,a=a,b=b,calibration_source='published Table 1',invalid_df=sum(dfs<=0),valid_df=sum(dfs>0),invalid_posterior=invalid,min_df=min(dfs),max_df=max(dfs),min_delta=min(deltas),median_delta=median(deltas),max_delta=max(deltas),probability=NA_real_,mean_n_per_arm=NA_real_,status=if(invalid)'blocked at first reference posterior' else 'first look valid; later analyses not evaluated')
  altrows[[g]]<-data.frame(group=g,table=r$table,mu0=r$mu0,m=r$m,sd0=r$sd0,trials=B,seed=seed,a=ac$a,b=ac$b,calibration_source='earlier recalibration; supplementary same-calibration formula check',invalid_df=sum(df_alt<=0),valid_df=sum(df_alt>0),min_df=min(df_alt),max_df=max(df_alt),probability=NA_real_,mean_n_per_arm=NA_real_)
  write(do.call(rbind,altrows),'printed_recalibrated_audit.csv')
  write(do.call(rbind,audits),'printed_normal_audit.csv');write(do.call(rbind,examples),'printed_examples.csv')
  cat('Printed normal configuration',g,'of',nrow(groups),':',invalid,'/',B,'invalid\n');flush.console()
 }
 audit<-do.call(rbind,audits)
 cells<-merge(selected,audit[c('table','mu0','m','sd0','group','invalid_posterior','status')],by=c('table','mu0','m','sd0'),sort=FALSE)
 cells$paper_probability<-NULL;cells$paper_n_per_arm<-NULL
 cells$probability<-NA_real_;cells$mean_n_per_arm<-NA_real_;write(cells,'printed_table_status.csv')
 bins<-list();z<-0L
 for(m in c(600,1000))for(p0 in c(.5,.2,.8,.1,.9)){
  z<-z+1L;seed<-27122800+z;set.seed(seed);n<-300;B<-10000L
  sc<-median(max(m,n)^.25*abs(p0-rbinom(B,n,0)/n));sd<-median(max(m,n)^.25*abs(p0-rbinom(B,n,.223*p0)/n))
  b<-(qlogis(.99)-qlogis(.001))/(log(sd)-log(sc));a<--qlogis(.99)-b*log(sc)
  native<-try(cpp_anchors(sc,sd),silent=TRUE);stopifnot(inherits(native,'try-error'))
  bins[[z]]<-data.frame(m=m,p0=p0,x0=round(m*p0),n_cal=n,replicates_per_anchor=B,seed=seed,gamma_c=0,gamma_d=.223,pc=0,pd=.223*p0,sc=sc,sd=sd,unconstrained_a=a,unconstrained_b=b,status='blocked: b must be positive')
 }
 write(do.call(rbind,bins),'binary_literal.csv')
 cat('All 10 literal binary calibration settings blocked.\n')
}
if(args[1]=='plan-b'){
 existing<-read.csv(file.path(method,'runs/plan_b_results.csv'));results<-list()
 for(i in seq_len(nrow(existing))){
  r<-existing[i,];cal<-cpp_calibrate_binary_exact(round(r$m*r$mu0),r$m,300,r$mu0,r$mu0*exp(.223))
  ans<-cpp_simulate('binary','CPP',r$mu0,.5,r$mu_test,r$m,calibration=cal,trials=10000,seed=r$seed,nodes=96)$summary
  near(unlist(ans[c('probability','mean_n_per_arm')]),unlist(r[c('probability','mean_n_per_arm')]),1e-9)
  ans$table<-3;ans$mapping<-'log_RR';results[[i]]<-ans;write(do.call(rbind,results),'plan_b_results.csv')
  cat('Plan B',i,'/ 40 matches\n');flush.console()
 }
}

if(args[1]=='derived'){
 existing<-read.csv(file.path(method,'runs/normal_results.csv'));cal<-read.csv(file.path(method,'runs/normal_calibration.csv'));history<-read.csv(file.path(method,'runs/calibration_history.csv'));results<-list();last<-NULL
 for(i in seq_len(nrow(existing))){
  r<-existing[i,];cc<-cal[cal$group==r$calibration_group,]
  if(is.null(last)||last!=cc$group){
   fit<-cpp_calibrate_normal(history$value[history$group==cc$group],cc$n_cal,0,.223,replicates=10000,seed=cc$calibration_seed)
   near(c(fit$a,fit$b),c(cc$a,cc$b),1e-9);last<-cc$group
  }
  ans<-cpp_simulate('normal','CPP',r$mu0,0,r$mu_test,r$m,calibration=fit,sd0=r$sd0,trials=10000,seed=r$seed,nodes=96,posterior_form='derived')$summary
  near(unlist(ans[c('probability','mean_n_per_arm')]),unlist(r[c('probability','mean_n_per_arm')]),1e-9)
  ans$table<-r$table;ans$sd0<-r$sd0;ans$calibration_group<-r$calibration_group;results[[i]]<-ans
  write(do.call(rbind,results),'normal_results.csv');cat('Normal scenario',i,'/ 50 matches\n');flush.console()
 }
}
