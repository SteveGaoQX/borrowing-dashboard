aa<-commandArgs(FALSE);task<-dirname(normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)])))
.libPaths(c(file.path(dirname(task),'A4_T3_1/library'),.libPaths()));library(RBesT)
compact_map<-function(x){
 z<-matrix(as.numeric(x),nrow=nrow(x),dimnames=dimnames(x))
 for(nm in intersect(names(attributes(x)),c('link','class','likelihood','df','nobs','lli','Nc','tol','traceLli')))attr(z,nm)<-attr(x,nm)
 z
}
rr<-list()
for(s in c(1,42,691,1000)){
 d<-if(s==691)file.path(task,'refinements/adapt099/runs/replicate_0691')else file.path(task,'runs',sprintf('replicate_%04d',s))
 ca<-readRDS(file.path(d,'map_cache.rds'));slim<-compact_map(ca$map)
 for(hz in c(.3,.7)){
  trial<-function(map){assign('.Random.seed',ca$rng_after_map,envir=.GlobalEnv);r<-rpois(1,hz*30);pp<-vapply(seq(0,1,.01),function(w){p<-robustify(map,weight=w,mean=ca$vague_mean,n=1);F<-pmix(preddist(p,n=30),r);2*min(F,1-F)},0.);i<-which(pp>=.75);we<-if(length(i))seq(0,1,.01)[min(i)]else 1
   t(vapply(c(we,0,.5,1),function(w){p<-postmix(robustify(map,weight=w,mean=ca$vague_mean,n=1),n=30,m=r/30);dr<-rmix(p,20000);c(r,w,mean(dr<.5),median(dr))},numeric(4)))
  }
  a<-trial(ca$map);b<-trial(slim)
  rr[[length(rr)+1]]<-data.frame(replicate=s,hazard=hz,max_difference=max(abs(a-b)),pass=identical(a,b))
 }
}
r<-do.call(rbind,rr);write.csv(r,file.path(task,'results/compact_cache_equivalence.csv'),row.names=FALSE);stopifnot(all(r$pass))
# Write portable lightweight runtime caches in a sibling tree; original full fits are retained locally.
root<-file.path(dirname(task),'A6_survival_validation_light')
for(f in c(list.files(file.path(task,'runs'),pattern='map_cache[.]rds$',recursive=TRUE,full.names=TRUE),list.files(file.path(task,'refinements'),pattern='map_cache[.]rds$',recursive=TRUE,full.names=TRUE))){
 ca<-readRDS(f);ca$map<-compact_map(ca$map);rel<-substring(f,nchar(task)+2);out<-file.path(root,rel);dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE);saveRDS(ca,out)
}
cat('8 exact compact-cache checks PASS; lightweight caches prepared\n')
