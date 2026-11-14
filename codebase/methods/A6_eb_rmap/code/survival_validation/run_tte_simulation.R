aa<-commandArgs(FALSE);task<-dirname(normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)])))
.libPaths(c(file.path(dirname(task),'A4_T3_1/library'),.libPaths()));library(RBesT);library(dplyr);library(tibble);library(jsonlite);library(posterior)
sdk<-'/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk';if(dir.exists(sdk))Sys.setenv(SDKROOT=sdk)
hazards<-c(.3,.4,.5,.6,.7);histE<-c(5,10,15,20)
runone<-function(s){
 d<-file.path(task,'runs',sprintf('replicate_%04d',s));dir.create(d,showWarnings=FALSE)
 cp<-file.path(d,'map_cache.rds');warnings<-character()
 result<-tryCatch(withCallingHandlers({
  if(file.exists(cp))cache<-readRDS(cp)else{
   set.seed(s+712L);hist_r<-rpois(rep(1,4),.4*histE);histdt<-data.frame(study=1:4,r=hist_r,exp=histE)
   a<-suppressMessages(gMAP(r~1+offset(log(exp))|study,data=histdt,family=poisson,tau.dist='HalfNormal',tau.prior=cbind(0,.5),beta.prior=cbind(0,10)))
   map<-automixfit(a);rng_after_map<-.Random.seed
   sm<-as.data.frame(posterior::summarise_draws(a$draws));dd<-a$draws_diag
   diag<-list(max_rhat=max(sm$rhat),min_bulk_ess=min(sm$ess_bulk),saved_draw_divergences=sum(dd[,,'divergent__']),max_saved_treedepth=max(dd[,,'treedepth__']),settings=a$metadata_mcmc,diagnostic_scope='thinned saved draw diagnostics, not all unsaved transitions')
   cache<-list(map=map,rng_after_map=rng_after_map,historical=histdt,seed=s+712L,vague_mean=unname(summary(map)[4]),vague_center_field=names(summary(map))[4],diagnostics=diag,warnings=warnings)
   saveRDS(cache,cp);saveRDS(list(draws=a$draws,diagnostics=a$draws_diag),file.path(d,'MAP_draws.rds'))
   write.csv(sm,file.path(d,'MAP_posterior_summary.csv'),row.names=FALSE);write.csv(histdt,file.path(d,'historical.csv'),row.names=FALSE);write.csv(as.matrix(map),file.path(d,'MAP_mixture.csv'),row.names=TRUE);write_json(diag,file.path(d,'MAP_diagnostics.json'),auto_unbox=TRUE,pretty=TRUE)
  }
  fp<-file.path(d,'actual.csv');if(file.exists(fp))return(read.csv(fp))
  map<-cache$map;vmean<-cache$vague_mean;rows<-list()
  for(h in seq_along(hazards)){
   assign('.Random.seed',cache$rng_after_map,envir=.GlobalEnv)
   r<-rpois(1,hazards[h]*30)
   pp<-vapply(seq(0,1,.01),function(w){prior<-robustify(map,weight=w,mean=vmean,n=1);F<-pmix(preddist(prior,n=30),r);2*min(F,1-F)},0.)
   good<-which(pp>=.75);w<-if(length(good))seq(0,1,.01)[min(good)]else 1
   for(k in 1:4){
    ww<-c(w,0,.5,1)[k];prior<-robustify(map,weight=ww,mean=vmean,n=1);po<-postmix(prior,n=30,m=r/30);dr<-rmix(po,20000)
    rows[[length(rows)+1]]<-data.frame(replicate=s,seed=s+712L,hazard=hazards[h],events=r,exposure=30,method=c('EB','MAP','rMAP50','VagueOnly')[k],weight=ww,vague_mean=vmean,decision=as.integer(mean(dr<.5)>.9),estimate=median(dr),posterior_success_sample=mean(dr<.5))
   }
  }
  out<-do.call(rbind,rows);write.csv(out,fp,row.names=FALSE);if(s%%10==0)cat('DONE replicate',s,format(Sys.time()),'\n');flush.console();out
 },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){writeLines(conditionMessage(e),file.path(d,'ERROR.txt'));structure(list(error=conditionMessage(e),replicate=s),class='tte_error')})
 if(length(warnings))writeLines(unique(warnings),file.path(d,'warnings.txt'))
 result
}
N<-if('--pilot'%in%commandArgs(TRUE))4L else 1000L
r<-parallel::mclapply(seq_len(N),runone,mc.cores=4,mc.preschedule=FALSE)
failed<-vapply(r,function(x)inherits(x,'tte_error')||inherits(x,'try-error'),TRUE)
if(any(failed))stop(sum(failed),' replicates failed; no failed rows are silently removed')
x<-do.call(rbind,r)
if(N<1000){write.csv(x,file.path(task,'results/pilot_results.csv'),row.names=FALSE);cat('PILOT complete\n');quit(save='no')}
stopifnot(nrow(x)==1000*5*4,all(is.finite(x$estimate)))
write.csv(x,file.path(task,'results/TTE_replicate_results.csv'),row.names=FALSE)
z<-do.call(rbind,lapply(split(x,list(x$hazard,x$method),drop=TRUE),function(a){bi<-mean(a$estimate)-a$hazard[1];data.frame(Hazard=a$hazard[1],Method=a$method[1],N=nrow(a),PoS=mean(a$decision),PoS_MCSE=sqrt(mean(a$decision)*(1-mean(a$decision))/nrow(a)),Estimate=mean(a$estimate),Bias=bi,Bias_MCSE=sd(a$estimate)/sqrt(nrow(a)),Variance=var(a$estimate),MSE=bi^2+var(a$estimate))}))
write.csv(z,file.path(task,'results/TTESim_reproduced.csv'),row.names=FALSE);cat('FINISHED 1000 historical refits; 5000 current-trial cases\n')
