args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1) stop('Supply one empty output-directory path')
script <- normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))
inputs <- read.csv(file.path(dirname(script),'input.csv'))
out <- args[1]
if(dir.exists(out) && length(list.files(out))) stop('Output directory must be empty')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(requireNamespace('StudyPrior',quietly=TRUE),as.character(packageVersion('StudyPrior'))=='0.0.16')
fits <- list(); comparisons <- list()
for(i in seq_len(nrow(inputs))) {
 d <- inputs[i,];set.seed(d$seed);start <- proc.time()[3]
 warnings <- character()
 fit <- withCallingHandlers(StudyPrior::normal.PP.EB(x=d$historical_mean,sd=d$historical_se,X=d$current_mean,SD=d$current_se),warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 pp <- attr(fit,'parameters');actual <- as.numeric(pp$d)
 vh <- d$historical_se^2;vc <- d$current_se^2;gap <- d$current_mean-d$historical_mean
 # Independently derived Gaussian predictive variance optimum: max(gap^2, vh+vc).
 reference <- vh/(max(gap^2,vh+vc)-vc)
 # Independent stable scalar optimization; endpoints included explicitly.
 log_predictive <- function(delta) if(delta<=0) -Inf else dnorm(d$current_mean,d$historical_mean,sqrt(vc+vh/delta),log=TRUE)
 scalar <- optimize(log_predictive,c(1e-12,1),maximum=TRUE,tol=1e-12)
 candidates <- c(scalar$maximum,1)
 opt_ref <- candidates[which.max(vapply(candidates,log_predictive,numeric(1)))]
 fits[[i]] <- data.frame(case_id=d$case_id,execution='initial',function_name='StudyPrior::normal.PP.EB',package_version=as.character(packageVersion('StudyPrior')),seed=d$seed,delta_hat=actual,optimizer_code=as.numeric(pp$optim$convcode[1]),elapsed_seconds=proc.time()[3]-start,warning=paste(unique(warnings),collapse=' | '))
 for(kind in c('package_vs_closed_form','independent_optimizer_vs_closed_form')) {
  value <- if(kind=='package_vs_closed_form') actual else opt_ref
  comparisons[[length(comparisons)+1]] <- data.frame(case_id=d$case_id,check=kind,actual=value,reference=reference,difference=value-reference,tolerance=if(kind=='package_vs_closed_form')d$delta_tolerance else 1e-8,pass=abs(value-reference)<=if(kind=='package_vs_closed_form')d$delta_tolerance else 1e-8)
 }
}
write.csv(do.call(rbind,fits),file.path(out,'fits.csv'),row.names=FALSE)
write.csv(do.call(rbind,comparisons),file.path(out,'comparisons.csv'),row.names=FALSE)
pkgs <- c('StudyPrior','optimx','optimr','optextras','Rvmmin','Rcgmin','setRNG','pracma','numDeriv','VGAM','BB','cubature','mvtnorm')
versions <- setNames(lapply(pkgs,function(p)as.character(packageVersion(p))),pkgs)
jsonlite::write_json(list(R=R.version.string,platform=R.version$platform,packages=versions),file.path(out,'environment.json'),pretty=TRUE,auto_unbox=TRUE)
print(do.call(rbind,comparisons))
if(!all(do.call(rbind,comparisons)$pass)) stop('A numerical check failed; retained results must be inspected')
