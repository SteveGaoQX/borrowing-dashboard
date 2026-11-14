aa<-commandArgs(FALSE);task<-dirname(normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)])))
.libPaths(c(file.path(dirname(task),'A4_T3_1/library'),.libPaths()));library(RBesT);library(dplyr);library(tibble)
sdk<-'/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk';if(dir.exists(sdk))Sys.setenv(SDKROOT=sdk)
rows<-list()
for(s in c(1,42)){
 cache<-readRDS(file.path(task,'runs',sprintf('replicate_%04d',s),'map_cache.rds'));actual<-read.csv(file.path(task,'runs',sprintf('replicate_%04d',s),'actual.csv'))
 set.seed(s+712);hist_exp<-c(5,10,15,20);hist_r<-rpois(rep(1,4),.4*hist_exp);histdt<-tibble(study=1:4,r=hist_r,exp=hist_exp)
 a<-gMAP(r~1+offset(log(exp))|study,data=histdt,family=poisson,tau.dist='HalfNormal',tau.prior=cbind(0,.5),beta.prior=cbind(0,10));map<-automixfit(a);rs<-.Random.seed
 rng_ok<-identical(rs,cache$rng_after_map);map_diff<-max(abs(as.matrix(map)-as.matrix(cache$map)))
 for(hz in c(.3,.7)){
  assign('.Random.seed',rs,envir=.GlobalEnv);r<-rpois(1,hz*30)
  wv<-seq(0,1,.01);pp<-vapply(wv,function(w){pr<-robustify(map,weight=w,mean=summary(map)[4],n=1);F<-pmix(preddist(pr,n=30),r);2*min(F,1-F)},0.)
  ix<-which(pp>=.75);we<-if(length(ix))wv[min(ix)]else 1
  for(k in 1:4){w<-c(we,0,.5,1)[k];po<-postmix(robustify(map,weight=w,mean=summary(map)[4],n=1),n=30,m=r/30);dr<-rmix(po,20000);med<-median(dr);dec<-as.integer(mean(dr<.5)>.9)
   z<-actual[abs(actual$hazard-hz)<1e-10&actual$method==c('EB','MAP','rMAP50','VagueOnly')[k],]
   dif<-abs(med-z$estimate)
   rows[[length(rows)+1]]<-data.frame(replicate=s,hazard=hz,method=z$method,history_match=all(hist_r==cache$historical$r),map_max_difference=map_diff,rng_state_identical=rng_ok,current_events_match=r==z$events,weight_match=abs(w-z$weight)<1e-12,median_difference=dif,decision_match=dec==z$decision,pass=all(hist_r==cache$historical$r)&&map_diff<1e-12&&rng_ok&&r==z$events&&abs(w-z$weight)<1e-12&&dif<1e-12&&dec==z$decision)
  }
 }
}
z<-do.call(rbind,rows);write.csv(z,file.path(task,'results/cache_equivalence.csv'),row.names=FALSE);stopifnot(all(z$pass));cat(nrow(z),'fresh-refit versus reused-prior/RNG checks PASS\n')
