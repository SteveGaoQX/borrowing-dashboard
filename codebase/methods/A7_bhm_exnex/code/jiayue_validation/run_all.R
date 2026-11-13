a<-commandArgs(FALSE);f<-sub('^--file=','',a[grepl('^--file=',a)]);code<-normalizePath(dirname(f));method<-normalizePath(file.path(code,'../..'));args<-commandArgs(TRUE)
# Default is a transparent saved-evidence audit, not a new MCMC run.
if(!('--refit'%in%args||'--replay'%in%args)){p<-Sys.which('python3');if(!nzchar(p))stop('python3 required for saved-evidence audit');quit(status=system2(p,shQuote(file.path(code,'verify.py'))))}
work<-Sys.getenv('A7_VALIDATION_WORKDIR',unset=file.path(method,'runs/_replay'));dir.create(work,recursive=TRUE,showWarnings=FALSE);work<-normalizePath(work);Sys.setenv(A7_VALIDATION_WORKDIR=work)
fits<-list.files(file.path(work,'runs'),pattern='^draws[.]rds$',recursive=TRUE,full.names=TRUE)
if('--refit'%in%args&&length(fits))stop('Refit requires an empty workspace. Choose a new A7_VALIDATION_WORKDIR, or --replay to reuse saved chains.')
if('--replay'%in%args&&!length(fits))stop('Replay needs the separately archived selected chains. Set A7_VALIDATION_WORKDIR to the extracted full evidence directory, or use --refit with installed dependencies.')
dir.create(file.path(work,'runs'),showWarnings=FALSE);dir.create(file.path(work,'results'),showWarnings=FALSE)
if(!dir.exists(file.path(work,'reference')))file.copy(file.path(code,'reference'),work,recursive=TRUE)
tasks<-if('--refit'%in%args)c('run_binary.R','run_continuous.R','run_historicalborrow_native.R','check_exnexstan.R','run_onco_bug_reference.R','run_native_EXprob.R','rebuild_onco_selected.R','audit_continuous_diagnostics.R')else character()
tasks<-c(tasks,'independent_binary_reference.R','check_binary.R','check_continuous.R','check_bug_cross.R','collect_diagnostics.R','plot_results.R')
for(t in tasks){cat('RUN',t,'\n');flush.console();rc<-system2(file.path(R.home('bin'),'Rscript'),shQuote(file.path(code,t)));if(rc!=0)stop(paste(t,'failed',rc))}
cat('Results written to',file.path(work,'results'),'\nOriginal reviewed records in runs/1-6 are not silently overwritten. Paper differences and sampler warnings must be reviewed again.\n')
