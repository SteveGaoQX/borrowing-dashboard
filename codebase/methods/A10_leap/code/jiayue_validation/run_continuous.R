# Native continuous LEAP check plus independent Gaussian-regression quadrature.
# Requires installed dependencies. Writes only compact tables to an empty output directory.
aa<-commandArgs(FALSE);ff<-sub('^--file=','',grep('^--file=',aa,value=TRUE)[1]);script_dir<-dirname(normalizePath(ff))
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop('Supply an empty output directory outside the method folder.')
here<-path.expand(args[1]);dir.create(here,recursive=TRUE,showWarnings=FALSE)
if(length(list.files(here,all.files=TRUE,no..=TRUE)))stop('Output directory must be empty.')
here<-normalizePath(here);method<-normalizePath(file.path(script_dir,'../..'))
if(here==method || startsWith(here,paste0(method,.Platform$file.sep)))stop('Output must be outside the method folder.')
suppressPackageStartupMessages({library(hdbayes);library(posterior);library(cmdstanr);library(jsonlite)})
stopifnot(as.character(packageVersion('hdbayes'))=='0.2.0',as.character(cmdstanr::cmdstan_version())=='2.40.0')
# New continuous example: same structural covariates; normal response with variance one.
set.seed(20261116)
mk<-function(n,treat,shift=rep(0,n)){x<-rnorm(n);data.frame(y=rnorm(n,-1+.8*x+.5*treat+shift,1),treat=treat,x=x)}
curr<-mk(100,rep(c(0,1),each=50));shifted<-rbinom(200,1,.3);hist<-mk(200,rep(0,200),2*shifted)
input<-rbind(data.frame(cohort='current',curr,simulated_shifted=NA),data.frame(cohort='historical',hist,simulated_shifted=shifted));write.csv(input,file.path(here,'input.csv'),row.names=FALSE,na='')
capture<-new.env();options(A10.cont_capture=capture)
trace('rename.params',where=asNamespace('hdbayes'),print=FALSE,tracer=quote({e<-getOption('A10.cont_capture');e$dg<-fit$diagnostic_summary(quiet=TRUE);e$all<-as.data.frame(fit$summary())}))
common<-list(formula=y~treat+x,family=gaussian('identity'),data.list=list(curr,hist),beta.mean=0,beta.sd=10,disp.mean=0,disp.sd=10,chains=4,iter_warmup=2000,iter_sampling=4000,adapt_delta=.99,max_treedepth=12,refresh=0)
ids<-c('continuous_free','continuous_near_one','continuous_near_zero','continuous_pooling','continuous_no_borrow');models<-c('glm.leap','glm.leap','glm.leap','glm.pp','glm.post');rows<-list()
write_rows<-function(rows,path){keys<-unique(unlist(lapply(rows,names)));tab<-do.call(rbind,lapply(rows,function(r){v<-setNames(as.list(rep(NA,length(keys))),keys);v[names(r)]<-r;as.data.frame(v,check.names=FALSE)}));write.csv(tab,path,row.names=FALSE,na='');tab}
for(i in seq_along(ids)){
 id<-ids[i];op<-common;op$seed<-20261116+i-1
 if(models[i]=='glm.leap'){op$K<-2;op$prob.conc<-c(1,1);op$gamma.lower<-if(i==2).999 else 0;op$gamma.upper<-if(i==3).001 else 1}
 if(models[i]=='glm.pp')op$a0.vals<-1
 if(models[i]=='glm.post')op$data.list<-list(curr)
 dd<-tempfile('a10-continuous-native-');dir.create(dd);op$output_dir<-dd
 cat('START ',id,'\n');flush.console();tt<-system.time(d<-do.call(getExportedValue('hdbayes',models[i]),op))
 s<-as.data.frame(summarise_draws(d,mean=mean,sd=sd,mcse=mcse_mean,rhat=rhat,ess_bulk=ess_bulk))
 dg<-capture$dg
 a<-capture$all;a<-a[is.finite(a$rhat),]
 r<-list(fit_id=id,model=models[i],seed=op$seed,data_seed=20261116,n_current=100,n_historical=200,chains=4,warmup=2000,sampling=4000,adapt_delta=.99,max_treedepth=12,gamma_lower=if(models[i]=='glm.leap')op$gamma.lower else NA,gamma_upper=if(models[i]=='glm.leap')op$gamma.upper else NA,a0=if(i==4)1 else NA,elapsed_seconds=unname(tt['elapsed']),divergences=sum(dg$num_divergent),max_depth_hits=sum(dg$num_max_treedepth),min_ebfmi=min(dg$ebfmi),all_max_rhat=max(a$rhat),all_min_bulk_ess=min(a$ess_bulk))
 vm<-c('(Intercept)'='intercept','treat'='treat','x'='x','probs[1]'='gamma');vm<-c(vm,if(models[i]=='glm.leap')c('dispersion[1]'='variance')else c('dispersion'='variance'))
 for(j in seq_len(nrow(s)))if(s$variable[j]%in%names(vm))for(k in c('mean','sd','mcse','rhat','ess_bulk'))r[[paste(vm[s$variable[j]],k,sep='_')]]<-s[[k]][j]
 rows[[i]]<-r;write_rows(rows,file.path(here,'fits.csv'));unlink(dd,recursive=TRUE);cat('DONE ',id,' time=',r$elapsed_seconds,' Rhat=',r$all_max_rhat,' ESS=',r$all_min_bulk_ess,'\n');flush.console()
}
untrace('rename.params',where=asNamespace('hdbayes'))
# Independent one-dimensional quadrature for Gaussian regression: integrate beta analytically,
# then integrate phi=variance numerically. Prior beta~N(0,100 I), phi~half-Normal(0,10).
reference<-function(dat){X<-model.matrix(~treat+x,dat);y<-dat$y;n<-length(y);xtx<-crossprod(X);xty<-crossprod(X,y);yty<-sum(y^2);p<-ncol(X)
 calc<-function(t){phi<-exp(t);A<-xtx/phi+diag(1/100,p);b<-xty/phi;V<-solve(A);mu<-as.vector(V%*%b);lw<--n/2*t-as.numeric(determinant(A,logarithm=TRUE)$modulus)/2-(yty/phi-sum(b*mu))/2-.5*(phi/10)^2+t;list(logw=lw,means=c(mu,phi))}
 peak<-optimize(function(t)-calc(t)$logw,c(-10,8))$minimum;mx<-calc(peak)$logw
 ints<-function(j,rel){integrate(Vectorize(function(t){cc<-calc(t);exp(cc$logw-mx)*if(j==0)1 else cc$means[j]}),lower=-12,upper=12,rel.tol=rel,subdivisions=2000)$value}
 den<-ints(0,1e-10);a<-vapply(1:4,function(j)ints(j,1e-10)/den,numeric(1));den2<-ints(0,1e-8);b<-vapply(1:4,function(j)ints(j,1e-8)/den2,numeric(1));data.frame(coefficient=c('intercept','treat','x','variance'),reference_mean=a,numerical_stability=abs(a-b))}
refs<-rbind(data.frame(reference_fit=ids[4],reference(rbind(curr,hist))),data.frame(reference_fit=ids[5],reference(curr)));write.csv(refs,file.path(here,'quadrature.csv'),row.names=FALSE)
checks<-list()
for(pair in list(c(2,4),c(3,5)))for(v in c('intercept','treat','x','variance')){a<-rows[[pair[1]]];b<-rows[[pair[2]]];diff<-a[[paste0(v,'_mean')]]-b[[paste0(v,'_mean')]];tol<-3*sqrt(a[[paste0(v,'_mcse')]]^2+b[[paste0(v,'_mcse')]]^2);checks[[length(checks)+1]]<-list(check='bounded_limit',fit=a$fit_id,reference=b$fit_id,coefficient=v,difference=diff,tolerance=tol,pass=abs(diff)<=tol)}
for(i in seq_len(nrow(refs))){z<-refs[i,];a<-rows[[match(z$reference_fit,ids)]];v<-z$coefficient;diff<-a[[paste0(v,'_mean')]]-z$reference_mean;tol<-3*a[[paste0(v,'_mcse')]]+max(1e-9,10*z$numerical_stability);checks[[length(checks)+1]]<-list(check='independent_quadrature',fit=a$fit_id,reference='analytic_beta_plus_variance_quadrature',coefficient=v,difference=diff,tolerance=tol,pass=abs(diff)<=tol)}
z<-write_rows(checks,file.path(here,'comparisons.csv'));cat('Checks passed: ',sum(z$pass),'/',nrow(z),'\n');print(z)

if(!all(z$pass) || !all(vapply(rows,function(r)r$all_max_rhat<1.01 && r$all_min_bulk_ess>=400 && r$divergences==0 && r$max_depth_hits==0 && r$min_ebfmi>=.3,logical(1))))stop("Continuous numerical or sampler checks require review; inspect saved tables.")
