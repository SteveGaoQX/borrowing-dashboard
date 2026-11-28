args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1, as.character(packageVersion('StudyPrior'))=='0.0.16')
if(dir.exists(args[1]) && length(list.files(args[1]))) stop('Use an empty output directory')
dir.create(args[1],recursive=TRUE,showWarnings=FALSE)
rows <- lapply(seq(-1.6,2.4,by=.05),function(current) {
 set.seed(20261019); warnings <- character(); start <- proc.time()[3]
 fit <- withCallingHandlers(StudyPrior::normal.PP.EB(.4,sqrt(.1),current,sqrt(.02)),warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 p <- attr(fit,'parameters'); delta <- as.numeric(p$d); ref <- .1/(max((current-.4)^2,.1+.02)-.02)
 data.frame(current_mean=current,historical_mean=.4,historical_se=sqrt(.1),current_se=sqrt(.02),seed=20261019,delta_hat=delta,reference=ref,absolute_error=abs(delta-ref),tolerance=1e-4,optimizer_code=p$optim$convcode[1],classification=if(is.na(delta))'NA' else if(abs(delta-ref)<=1e-4)'correct' else 'silent_wrong',warning=paste(unique(warnings),collapse=' | '),elapsed_seconds=proc.time()[3]-start)
})
result <- do.call(rbind,rows)
write.csv(result,file.path(args[1],'conflict_grid.csv'),row.names=FALSE,na='NA')
jsonlite::write_json(list(R=R.version.string,platform=R.version$platform,StudyPrior=as.character(packageVersion('StudyPrior')),optimx=as.character(packageVersion('optimx'))),file.path(args[1],'conflict_environment.json'),pretty=TRUE,auto_unbox=TRUE)
print(table(result$classification)); print(result[which.min(abs(result$current_mean-.9)),]); print(result[which.min(abs(result$current_mean-1.5)),]);print(tail(result,1))
