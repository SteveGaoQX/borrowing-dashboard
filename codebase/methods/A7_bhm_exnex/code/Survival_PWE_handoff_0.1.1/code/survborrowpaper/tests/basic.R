library(survborrowpaper)
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr),error=function(e)e),'error'))
tiny <- data.frame(study=rep(c('H','current'),each=3),id=rep(1:3,2),
  time=rep(c(.25,1.5,2),2),status=rep(c(1,1,0),2))
x<-prepare_survival(tiny,'current',c(0,.5,1,1.5,2),'years',id_col='id')
stopifnot(all(x$events[1,]==c(1,0,1,0)),all(x$exposure[1,]==c(1.25,1,1,.5)))
bad<-tiny;bad$status[1]<-2;expect_error(prepare_survival(bad,'current',c(0,1,2),'years'))
expect_error(prepare_survival(tiny,'missing',c(0,1,2),'years'))
expect_error(prepare_survival(tiny,'current',c(0,1,1),'years'))
expect_error(prepare_survival(rbind(tiny,tiny[1,]),'current',c(0,1,2),'years',id_col='id'))
# Explicit event-code mapping.
d<-tiny;d$status<-ifelse(d$status==1,2,1)
x2<-prepare_survival(d,'current',c(0,.5,1,1.5,2),'years',event_value=2,censored_value=1)
stopifnot(identical(x$events,x2$events),identical(x$exposure,x2$exposure))
# Explicit control selection; no silent treatment mixing.
d<-rbind(transform(tiny,arm='control'),transform(tiny,arm='treatment'))
expect_error(prepare_survival(d,'current',c(0,1,2),'years'))
xc<-prepare_survival(d,'current',c(0,.5,1,1.5,2),'years',arm_col='arm',control_value='control')
stopifnot(identical(xc$events,x$events),xc$selection$excluded_by_arm==nrow(tiny))
# Variable interval count and delayed entry overlap.
d<-tiny;d$entry<-pmin(.1,d$time)
x7<-prepare_survival(d,'current',seq(0,2,length.out=8),'years',entry_col='entry')
stopifnot(x7$K==7,sum(x7$events)==sum(d$status),abs(sum(x7$exposure)-sum(d$time-d$entry))<1e-12)
# Equivalent individual / aggregate inputs.
a<-expand.grid(interval=1:4,study=x$studies,stringsAsFactors=FALSE)
a$events<-as.vector(t(x$events));a$exposure<-as.vector(t(x$exposure))
xa<-prepare_survival(a,'current',c(0,.5,1,1.5,2),'years',data_type='aggregate')
stopifnot(identical(x$events,xa$events),identical(x$exposure,xa$exposure))
p<-survival_prior(0,2,0,1,.5,log(.25),.707293)
ctl<-list(n_chains=2L,n_adapt=300L,n_burnin=100L,n_iter=100L,thin=1L)
fit<-suppressWarnings(fit_survival(x,'MAP',p,control=ctl,seed=501))
core<-getFromNamespace('fit_survival_borrowing','survborrowpaper')
direct<-suppressWarnings(core(x,'MAP',p,control=ctl,seed=501))
stopifnot(identical(fit$fit$theta_draws,direct$theta_draws))
s<-survival_draws(fit,c(0,.5,1,1.5,2))
stopifnot(all(s[,1]==1),all(s>=0&s<=1),all(s[,2:5]<=s[,1:4]))
stopifnot(nrow(summary(fit))==4,all(summary(fit)$lower<=summary(fit)$upper))
for(pr in c(0,1)) {
 z<-suppressWarnings(fit_survival(x,'RMAP',p,nex=list(strategy='explicit',mean=-1,sd=1,ex_probability=pr),
   control=ctl,seed=502))
 stopifnot(all(z$fit$posterior_ex_probability==pr))
}
# Target observations are excluded from the historical predictive fit.
h1<-suppressWarnings(core(x,'MAP_PRIOR',p,control=ctl,seed=101))
xx<-x;xx$events[xx$target_index,]<-0
h2<-suppressWarnings(core(xx,'MAP_PRIOR',p,control=ctl,seed=101))
stopifnot(identical(h1$theta_draws,h2$theta_draws))
# JSON round-trip on a short computation; diagnostics are not expected to pass.
ex<-system.file('examples',package='survborrowpaper')
env<-jsonlite::fromJSON(file.path(ex,'envelope_map.json'))
env$execution$mcmc<-ctl
out<-file.path(tempdir(),'survival_test.result.json')
r<-run_survival_envelope(env,file.path(ex,'dataset.json'),out)
stopifnot(r$status=='ok',jsonlite::fromJSON(out)$status=='ok',file.exists(paste0(out,'.aggregated.csv')))
env$config$method_id<-'NOT_A_METHOD'
r<-run_survival_envelope(env,file.path(ex,'dataset.json'),file.path(tempdir(),'failed.result.json'))
stopifnot(r$status=='failed',is.character(r$error))
cat('Data mapping, intervals, core regression, EX indicator endpoints, historical exclusion and JSON checks passed.\n')
# Original model strings are unchanged; source bytes retained for review.
original<-new.env(parent=globalenv())
sys.source(system.file('reference','original_core.R.txt',package='survborrowpaper'),envir=original)
stopifnot(identical(original$.paper_models,getFromNamespace('.paper_models','survborrowpaper')))
oldfit<-suppressWarnings(original$fit_survival_borrowing(x,'MAP',p,control=ctl,seed=501))
stopifnot(identical(fit$fit$theta_draws,oldfit$theta_draws))
cat('Original model strings and seeded MAP draws match the preserved original core.\n')
# Fiocco fixture uses paper-fixed NEX inputs and prepared aggregate data.
cfg<-fiocco_paper_inputs()
stopifnot(nrow(cfg$data)==120,length(unique(cfg$data$study))==10,length(cfg$time_breaks)==13,
  cfg$target_study=='10',length(cfg$nex$mean)==12,cfg$nex$strategy=='explicit',
  sum(cfg$data$events[cfg$data$study==10])==52)
fx<-prepare_survival(cfg$data,'10',cfg$time_breaks,'years',data_type='aggregate')
fr<-suppressWarnings(fit_survival(fx,'RMAP',cfg$hyperparameters$RMAP,times=1:4,
  nex=cfg$nex,control=ctl,seed=300))
stopifnot(is.null(fr$historical),identical(as.numeric(fr$nex$mean),cfg$nex$mean),fr$fit$seed==301)
cat('Fiocco aggregate public API and explicit NEX path checked.\n')
