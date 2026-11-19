source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))),'helpers.R'))
if(length(list.files(out,all.files=TRUE,no..=TRUE)))stop('Output directory must be empty.')
data<-setNames(lapply(c('binary','continuous','pwe'),function(ep){z<-read.csv(file.path(script_dir,paste0(ep,'_input.csv')));setNames(lapply(c('current','historical'),function(co){x<-z[z$cohort==co,,drop=FALSE];x[,setdiff(names(x),c('cohort','id')),drop=FALSE]}),c('current','historical'))}),c('binary','continuous','pwe'))
saveRDS(data,file.path(out,'data_LOCAL.rds'))
capture<-new.env();options(A15.capture=capture)
trace('rename.params',where=asNamespace('hdbayes'),print=FALSE,tracer=quote({e<-getOption('A15.capture');e$dg<-fit$diagnostic_summary(quiet=TRUE);e$sum<-as.data.frame(fit$summary())}))
# Serialization-only workaround for length-one Stan vectors; values/model unchanged.
for(nm in c('glm.post','glm.pp'))trace(nm,where=asNamespace('hdbayes'),at=4,print=FALSE,tracer=quote({for(k in c('mean_beta','sd_beta'))if(length(standat[[k]])==1)standat[[k]]<-array(standat[[k]],dim=1)}))
rows<-list()
for(ep in names(data))for(a in c(0,.5,1)){
 id<-paste0(ep,'_',if(a==0)'post'else paste0('pp',a));file<-file.path(out,paste0(id,'_LOCAL.rds'))
 if(file.exists(file)){r<-readRDS(file);rows[[length(rows)+1]]<-r$row;next}
 dl<-unname(data[[ep]]);op<-list(data.list=if(a==0)dl[1]else dl,get.loglik=TRUE,chains=4,iter_warmup=1000,iter_sampling=5000,seed=20261019,parallel_chains=4,refresh=0,adapt_delta=.99,max_treedepth=12)
 if(ep!='pwe'){op$formula<-y~1;op$family<-if(ep=='binary')binomial('logit')else gaussian('identity');op$beta.mean<-0;op$beta.sd<-10;if(ep=='continuous'){op$disp.mean<-0;op$disp.sd<-10};if(a>0)op$a0.vals<-a;fun<-get(if(a==0)'glm.post'else'glm.pp',asNamespace('hdbayes'))}
 else {op$formula<-Surv(time,event)~1;op$breaks<-c(0,2,4,8);op$base.hazard.mean<-0;op$base.hazard.sd<-10;if(a>0)op$a0<-a;fun<-if(a==0)pwe.post else pwe.pp}
 dir<-file.path(out,paste0(id,'_chains_LOCAL'));dir.create(dir,showWarnings=FALSE);op$output_dir<-dir
 cat('START ',id,'\n');flush.console();tt<-system.time(fit<-do.call(fun,op));s<-capture$sum;finite<-s[is.finite(s$rhat),];dg<-capture$dg
 row<-list(fit_id=id,endpoint=ep,model=if(ep=='pwe')if(a==0)'pwe.post'else'pwe.pp'else if(a==0)'glm.post'else'glm.pp',a0=a,seed=20261019,chains=4,warmup=1000,sampling=5000,adapt_delta=.99,max_treedepth=12,elapsed_seconds=unname(tt['elapsed']),divergences=sum(dg$num_divergent),max_depth_hits=sum(dg$num_max_treedepth),min_ebfmi=min(dg$ebfmi),max_rhat=max(finite$rhat),min_bulk_ess=min(finite$ess_bulk),n_loglik=sum(grepl('^log_lik',names(fit))))
 saveRDS(list(fit=fit,row=row,diagnostics=dg,summary=s),file);rows[[length(rows)+1]]<-row;write_rows(rows,file.path(out,'fits.csv'));cat('DONE ',id,' Rhat=',row$max_rhat,' ESS=',row$min_bulk_ess,' div=',row$divergences,'\n');flush.console()
}
write_rows(rows,file.path(out,'fits.csv'));untrace('rename.params',where=asNamespace('hdbayes'))

source(file.path(script_dir,'reference.R'))
