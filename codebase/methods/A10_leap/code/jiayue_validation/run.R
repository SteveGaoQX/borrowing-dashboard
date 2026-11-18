# Jiayue's recording wrapper. Calls native hdbayes 0.2.0; does not install or patch models.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Supply one empty output directory outside the checkout.')
ff <- sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(ff)); out <- path.expand(args[1])
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(length(list.files(out,all.files=TRUE,no..=TRUE))) stop('Output directory must be empty.')
out <- normalizePath(out)
# Refuse outputs inside this method folder; preserve the submitted evidence.
method <- normalizePath(file.path(here,'../..'))
if(out==method || startsWith(out,paste0(method,.Platform$file.sep))) stop('Use an output directory outside the method folder.')
for(pkg in c('hdbayes','posterior','cmdstanr')) if(!requireNamespace(pkg,quietly=TRUE)) stop('Missing installed package: ',pkg)
if(as.character(packageVersion('hdbayes'))!='0.2.0') stop('Expected hdbayes 0.2.0.')
if(as.character(cmdstanr::cmdstan_version())!='2.40.0') stop('Expected CmdStan 2.40.0 for this pinned rerun.')
x <- read.csv(file.path(here,'input.csv'));curr <- subset(x,cohort=='current',select=c(y,treat,x));hist <- subset(x,cohort=='historical',select=c(y,treat,x))
common <- list(formula=y~treat+x,family=binomial('logit'),data.list=list(curr,hist),beta.mean=0,beta.sd=10,refresh=0)
plans <- data.frame(fit_id=c('smoke','gamma_near_one','gamma_near_zero','pooling','no_borrow','smoke_extended'),model=c('glm.leap','glm.leap','glm.leap','glm.pp','glm.post','glm.leap'),seed=c(20261019,20261020,20261021,20261022,20261023,20261019),chains=c(2,4,4,4,4,4),warmup=c(500,2000,2000,2000,2000,2000),sampling=c(500,4000,4000,4000,4000,8000),gamma_lower=c(0,.999,0,NA,NA,0),gamma_upper=c(1,1,.001,NA,NA,1),a0=c(NA,NA,NA,1,NA,NA),adapt_delta=c(.8,.99,.99,.99,.99,.99),max_treedepth=c(10,12,12,12,12,12))
# Capture native fit diagnostics immediately before the package renames its draws.
# The package call still runs its unchanged model and returns its ordinary draws.
capture <- new.env(parent=emptyenv())
options(A10.compact_capture=capture)
trace('rename.params',where=asNamespace('hdbayes'),print=FALSE,tracer=quote({
 e <- getOption('A10.compact_capture')
 e$diagnostics <- fit$diagnostic_summary(quiet=TRUE)
 e$all_summary <- as.data.frame(fit$summary())
}))
all_rows <- list();varmap <- c('(Intercept)'='intercept','treat'='treat','x'='x','probs[1]'='gamma')
write_rows <- function(rows,file){
 keys <- unique(unlist(lapply(rows,names)))
 tab <- do.call(rbind,lapply(rows,function(r){v<-setNames(as.list(rep(NA,length(keys))),keys);v[names(r)]<-r;as.data.frame(v,check.names=FALSE)}))
 write.csv(tab,file,row.names=FALSE,na='');invisible(tab)
}
tryCatch({
 for(i in seq_len(nrow(plans))){
  p <- plans[i,];op <- common
  if(p$model=='glm.post') op$data.list <- list(curr)
  if(p$model=='glm.leap'){op$K<-2;op$prob.conc<-c(1,1);op$gamma.lower<-p$gamma_lower;op$gamma.upper<-p$gamma_upper}
  if(p$model=='glm.pp') op$a0.vals <- 1
  for(k in c('seed','chains'))op[[k]] <- p[[k]]
  op$iter_warmup<-p$warmup;op$iter_sampling<-p$sampling
  if(p$fit_id!='smoke'){op$adapt_delta<-p$adapt_delta;op$max_treedepth<-p$max_treedepth}
  scratch <- tempfile('a10-native-');dir.create(scratch);op$output_dir<-scratch
  capture$diagnostics<-NULL;capture$all_summary<-NULL
  t <- system.time(d <- do.call(getExportedValue('hdbayes',p$model),op))
  if(is.null(capture$diagnostics))stop('Native diagnostic capture did not run.')
  vars<-intersect(names(varmap),posterior::variables(d))
  ss<-as.data.frame(posterior::summarise_draws(posterior::subset_draws(d,variable=vars),mean=mean,sd=sd,mcse=posterior::mcse_mean,rhat=posterior::rhat,ess_bulk=posterior::ess_bulk))
  dg<-capture$diagnostics;active<-capture$all_summary[is.finite(capture$all_summary$rhat),]
  r<-c(list(fit_id=p$fit_id,execution='fresh_compact_rerun',summary_ref='',external_result=''),as.list(p[setdiff(names(p),'fit_id')]),list(elapsed_seconds=unname(t['elapsed']),exact_draw_replay='',diagnostics_captured='true',divergences=sum(dg$num_divergent),max_depth_hits=sum(dg$num_max_treedepth),min_ebfmi=min(dg$ebfmi),all_max_rhat=max(active$rhat),all_min_bulk_ess=min(active$ess_bulk)))
  for(j in seq_len(nrow(ss)))for(k in c('mean','sd','mcse','rhat','ess_bulk'))r[[paste(varmap[ss$variable[j]],k,sep='_')]]<-ss[[k]][j]
  all_rows[[length(all_rows)+1]]<-r
  write_rows(all_rows,file.path(out,'fits.csv'))
  # Native chains are temporary runtime files; the submission keeps one compact summary format.
  unlink(scratch,recursive=TRUE)
 }
},finally={untrace('rename.params',where=asNamespace('hdbayes'));options(A10.compact_capture=NULL)})
comparisons <- list()
for(pair in list(c('gamma_near_one','pooling'),c('gamma_near_zero','no_borrow'))){
 a<-all_rows[[which(vapply(all_rows,function(r)r$fit_id==pair[1],logical(1)))]]
 b<-all_rows[[which(vapply(all_rows,function(r)r$fit_id==pair[2],logical(1)))]]
 for(v in c('intercept','treat','x')){
  diff<-a[[paste0(v,'_mean')]]-b[[paste0(v,'_mean')]]
  tol<-3*sqrt(a[[paste0(v,'_mcse')]]^2+b[[paste0(v,'_mcse')]]^2)
  ok<-abs(diff)<=tol && a[[paste0(v,'_rhat')]]<1.01 && b[[paste0(v,'_rhat')]]<1.01 && a[[paste0(v,'_ess_bulk')]]>=400 && b[[paste0(v,'_ess_bulk')]]>=400
  comparisons[[length(comparisons)+1]]<-list(leap_fit=pair[1],reference_fit=pair[2],coefficient=v,difference=diff,tolerance=tol,pass_check=tolower(as.character(ok)))
 }
}
write_rows(comparisons,file.path(out,'comparisons.csv'))
# Do not report a fresh run as passing unless its numerical and sampler checks pass.
ext<-all_rows[[6]]
limits<-all_rows[2:5]
sampler_ok<-all(vapply(all_rows,function(r)r$divergences==0 && r$max_depth_hits==0 && r$min_ebfmi>=.3,logical(1)))
if(!all(vapply(comparisons,function(r)r$pass_check=='true',logical(1))) || !sampler_ok || ext$all_max_rhat>=1.01 || ext$all_min_bulk_ess<400)stop('Fresh sampling requires review; inspect the saved tables.')
cat('Fresh native checks passed. Tables: ',out,'\n',sep='')
