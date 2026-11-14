aa<-commandArgs(FALSE);task<-dirname(normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)])))
.libPaths(c(file.path(dirname(task),'A4_T3_1/library'),.libPaths()));library(RBesT);library(dplyr);library(tibble);library(jsonlite)
sdk<-'/Library/Developer/CommandLineTools/SDKs/MacOSX26.5.sdk';if(dir.exists(sdk))Sys.setenv(SDKROOT=sdk)
source(file.path(task,'reference/EBrmap/R/EB_rMAP.R'));source(file.path(task,'reference/EBrmap/R/wEB.R'))
b<-file.path(task,'runs/example');dir.create(b,showWarnings=FALSE)
# Evaluate only the two literal vectors from the unmodified author analysis script.
expr<-parse(file.path(task,'reference/paper_scripts/03-Analysis_TTE.R'))
for(e in expr)if(is.call(e)&&identical(e[[1]],as.name('<-'))&&as.character(e[[2]])%in%c('FIOCCO.n.events','FIOCCO.exp.time'))eval(e)
rmat<-matrix(FIOCCO.n.events,12,10);Emat<-matrix(FIOCCO.exp.time,12,10)
rvec<-colSums(rmat[1:6,]);Evec<-colSums(Emat[1:6,]);histdt<-data.frame(study=1:9,r=rvec[1:9],exp=Evec[1:9])
write.csv(data.frame(interval=rep(1:12,10),study=rep(1:10,each=12),events=as.vector(rmat),exposure_years=as.vector(Emat)),file.path(b,'Fiocco_intervals.csv'),row.names=FALSE)
write.csv(data.frame(study=1:10,events=rvec,exposure_years=Evec),file.path(b,'Fiocco_aggregated.csv'),row.names=FALSE)
set.seed(712)
f<-file.path(b,'map_hat.rds')
if(file.exists(f))map_hat<-readRDS(f)else{
 a<-gMAP(r~1+offset(log(exp))|study,data=histdt,family=poisson,tau.dist='HalfNormal',tau.prior=cbind(0,.5),beta.prior=cbind(0,10))
 saveRDS(a,file.path(b,'map_mcmc.rds'));map_hat<-automixfit(a);saveRDS(map_hat,f);capture.output(print(a),file=file.path(b,'MAP_summary.txt'))
}
write.csv(as.matrix(map_hat),file.path(b,'map_mixture.csv'),row.names=TRUE)
rows<-list();obs<-list()
for(g in c(.75,.85,.9,.95)){
 ob<-EB_rMAP(map_hat,mixgamma(c(1,.38,1)),g,117.6,c(0,51));saveRDS(ob,file.path(b,paste0('authors_gamma_',g,'.rds')));rows[[as.character(g)]]<-cbind(gamma=g,ob$wdt)
 w<-wEB(ob,32);po<-postmix(robustify(map_hat,weight=w,mean=.38,n=1),n=117.6,m=32/117.6)
 obs[[as.character(g)]]<-data.frame(gamma=g,events=32,exposure=117.6,weight=w,hazard_mean=summary(po)['mean'],hazard_median=qmix(po,.5),hazard_q025=qmix(po,.025),hazard_q975=qmix(po,.975))
}
write.csv(do.call(rbind,rows),file.path(b,'authors_weight_tables.csv'),row.names=FALSE);write.csv(do.call(rbind,obs),file.path(b,'observed_analysis.csv'),row.names=FALSE)
write_json(list(seed=712,model='constant-hazard exponential survival via event count and exposure; NOT PWE or two-arm treatment analysis',history_studies=9,current_events=rvec[10],current_exposure_years=Evec[10],vague_gamma_shape=.38,vague_gamma_rate=1,vignette_gamma=.9,vignette_weight_reference=.5,reference_source='authors TTE.Rmd prose; not independently read from journal paper',simulation_gamma=.75),file.path(b,'params.json'),auto_unbox=TRUE,pretty=TRUE)
capture.output(sessionInfo(),file=file.path(task,'results/sessionInfo.txt'))
cat('TTE example run; current events',rvec[10],'exposure',Evec[10],'MAP components',ncol(map_hat),'\n');print(do.call(rbind,obs))
