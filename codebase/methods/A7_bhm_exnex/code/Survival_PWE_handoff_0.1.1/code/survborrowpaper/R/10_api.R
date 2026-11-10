# Public API. Core JAGS definitions and fits remain in 00_paper_core.R.
.check_named <- function(x,allowed,label) {
  .paper_assert(is.list(x)&&(!length(x)||(!is.null(names(x))&&all(nzchar(names(x)))&&
    !anyDuplicated(names(x))&&all(names(x)%in%allowed))),paste('Invalid or unknown',label,'fields'))
  x
}
.prior_object <- function(x) {
  if(is.list(x)&&'Prior.mu.mean.ex'%in%names(x)) return(.paper_check_prior(x))
  .check_named(x,names(formals(survival_prior)),'prior')
  do.call(survival_prior,x)
}

prepare_survival <- function(data,target_study,time_breaks,time_unit,
    data_type=c('individual','aggregate'),study_col='study',time_col='time',
    status_col='status',event_value=1,censored_value=0,id_col=NULL,entry_col=NULL,
    arm_col=NULL,control_value=NULL) {
  data_type<-match.arg(data_type)
  if(is.character(data)&&length(data)==1L) data<-utils::read.csv(data,stringsAsFactors=FALSE,check.names=FALSE)
  .paper_assert(is.data.frame(data),'data must be a data.frame or CSV path')
  .paper_assert(!is.null(target_study),'target_study is required')
  original_n<-nrow(data)
  required<-c(study_col,if(data_type=='individual') c(time_col,status_col,id_col,entry_col),arm_col)
  .paper_assert(all(vapply(required,function(z)is.character(z)&&length(z)==1L,logical(1)))&&
    all(required%in%names(data)),'Mapped columns missing')
  if(!is.null(arm_col)) {
    .paper_assert(length(control_value)==1&&!is.na(control_value),'Specify control_value with arm_col')
    .paper_assert(!anyNA(data[[arm_col]]),'Missing arm labels')
    data<-data[as.character(data[[arm_col]])==as.character(control_value),,drop=FALSE]
  } else {
    .paper_assert(is.null(control_value),'control_value requires arm_col')
    if('arm'%in%names(data)) .paper_assert(!anyNA(data$arm)&&
      identical(unique(as.character(data$arm)),'control'),
      'Map arm_col/control_value explicitly when an arm column is present')
  }
  .paper_assert(nrow(data)>0,'No selected observations')
  if(data_type=='aggregate') {
    .paper_assert(is.null(id_col)&&is.null(entry_col),'id/entry mapping is individual-only')
    d<-data;d$study<-as.character(data[[study_col]])
    out<-prepare_survival_aggregate(d,time_breaks,target_study,time_unit)
  } else {
    .paper_assert(length(event_value)==1&&length(censored_value)==1&&
      !is.na(event_value)&&!is.na(censored_value)&&as.character(event_value)!=as.character(censored_value),
      'Distinct event and censor codes required')
    status<-as.character(data[[status_col]])
    .paper_assert(!anyNA(status)&&all(status%in%as.character(c(event_value,censored_value))),
      'Unknown or missing status code')
    d<-data.frame(study=as.character(data[[study_col]]),time=data[[time_col]],
      status=as.integer(status==as.character(event_value)))
    if(!is.null(id_col)) d$id<-data[[id_col]]
    if(!is.null(entry_col)) d$entry<-data[[entry_col]]
    out<-prepare_survival_individual(d,time_breaks,target_study,time_unit)
  }
  out$selection<-list(input_rows=original_n,selected_rows=nrow(data),
    excluded_by_arm=original_n-nrow(data),data_type=data_type,
    mapping=list(study=study_col,time=time_col,status=status_col,id=id_col,entry=entry_col,
      arm=arm_col,control_value=control_value,event_value=event_value,censored_value=censored_value))
  out
}

fit_survival <- function(data,method=c('MAP','RMAP','STRAT'),prior,
    times=data$time_breaks[-1],nex=NULL,historical_prior=NULL,
    control=list(),seed=501,credible_level=.95) {
  method<-match.arg(method)
  .paper_assert(inherits(data,'paper_survival_data'),'Use prepare_survival() first')
  .paper_assert(is.numeric(times)&&length(times)>0&&all(is.finite(times))&&!anyDuplicated(times)&&
    all(times>=0&times<=tail(data$time_breaks,1)),'Invalid evaluation times')
  .paper_assert(is.numeric(credible_level)&&length(credible_level)==1L&&
    is.finite(credible_level)&&credible_level>0&&credible_level<1,'Invalid credible level')
  .paper_assert(is.numeric(seed)&&length(seed)==1&&is.finite(seed)&&seed==floor(seed)&&
    seed>=1&&seed<.Machine$integer.max-1000,'Invalid seed')
  prior<-.prior_object(prior)
  historical<-NULL;nex_settings<-NULL;calls<-list()
  run_fit<-function(m,p,s,...) {
    calls[[length(calls)+1L]]<<-list(function_name='fit_survival_borrowing',method=m,seed=s)
    fit_survival_borrowing(data=data,method=m,prior=p,control=control,seed=s,...)
  }
  if(method=='RMAP') {
    .check_named(nex,c('strategy','mean','sd','ex_probability'),'nex')
    .paper_assert(!is.null(nex$sd)&&!is.null(nex$ex_probability),'Explicit NEX sd and EX prior probability required')
    strategy<-nex$strategy
    .paper_assert(is.character(strategy)&&length(strategy)==1&&strategy%in%c('explicit','historical_mean'),
      'NEX strategy must be explicit or historical_mean')
    ns<-.paper_vector(nex$sd,data$K,'NEX SD',TRUE)
    ep<-.paper_vector(nex$ex_probability,data$K,'EX probability')
    .paper_assert(all(ep>=0&ep<=1),'EX probabilities must lie in [0,1]')
    if(strategy=='explicit') {
      .paper_assert(is.null(historical_prior),'historical_prior unused with explicit NEX strategy')
      nm<-.paper_vector(nex$mean,data$K,'NEX means')
    } else {
      .paper_assert(is.null(nex$mean),'Do not provide mean with historical_mean strategy')
      .paper_assert(!is.null(historical_prior),'historical_prior must be explicit for historical_mean calibration')
      historical<-run_fit('MAP_PRIOR',.prior_object(historical_prior),seed)
      nm<-colMeans(historical$theta_draws)
    }
    nex_settings<-list(strategy=strategy,mean=nm,sd=ns,prior_ex_probability=ep)
    fit<-run_fit('EXNEX',prior,seed+1,nex_mean=nm,nex_sd=ns,ex_probability=ep)
  } else {
    .paper_assert(is.null(nex)&&is.null(historical_prior),'NEX/historical-prior settings are RMAP-only')
    fit<-run_fit(method,prior,seed)
  }
  dg<-diagnose_survival_fit(fit)
  hd<-if(!is.null(historical)) diagnose_survival_fit(historical) else NULL
  passed<-identical(dg$status,'screen_passed_not_validation')&&
    (is.null(hd)||identical(hd$status,'screen_passed_not_validation'))
  structure(list(method=method,formulation=if(method=='RMAP') 'paper interval-specific EXNEX' else
      if(method=='MAP') 'exchangeable MAC joint computation' else 'target-only time model',
    fit=fit,historical=historical,nex=nex_settings,input=data,times=as.numeric(times),
    credible_level=credible_level,diagnostics=list(target=dg,historical=hd,screen_passed=passed),
    executed_calls=calls,validation_status='development_not_fully_validated'),class='survborrow_fit')
}

survival_draws <- function(object,times=object$times) {
  .paper_assert(inherits(object,'survborrow_fit'),'Expected survborrow_fit')
  survival_probability(object$fit,times)
}
summary.survborrow_fit <- function(object,times=object$times,credible_level=object$credible_level,...) {
  .paper_assert(is.numeric(credible_level)&&length(credible_level)==1&&is.finite(credible_level)&&
    credible_level>0&&credible_level<1,'Invalid credible level')
  s<-survival_draws(object,times);alpha<-(1-credible_level)/2
  q<-t(apply(s,2,stats::quantile,probs=c(alpha,.5,1-alpha)))
  data.frame(method=object$method,time=times,mean=colMeans(s),median=q[,2],
    sd=apply(s,2,stats::sd),lower=q[,1],upper=q[,3],credible_level=credible_level,
    diagnostic_status=if(object$diagnostics$screen_passed) 'screen_passed_not_validation' else 'needs_attention',
    row.names=NULL)
}
print.survborrow_fit <- function(x,...) {
  cat('Survival borrowing development fit:',x$method,'\n',x$formulation,'\n')
  print(summary(x),...);invisible(x)
}
plot.survborrow_fit <- function(x,...) {
  b<-x$input$time_breaks
  tt<-sort(unique(c(seq(0,tail(b,1),length.out=101),b,x$times)))
  sm<-summary(x,times=tt)
  graphics::plot(sm$time,sm$median,type='n',ylim=c(0,1),xlab=paste('Time (',x$input$time_unit,')',sep=''),
    ylab='Target control survival probability',...)
  graphics::polygon(c(sm$time,rev(sm$time)),c(sm$lower,rev(sm$upper)),
    col=grDevices::adjustcolor('steelblue',alpha.f=.2),border=NA)
  graphics::lines(sm$time,sm$median,col='steelblue',lwd=2)
  invisible(sm)
}
.aggregate_view <- function(input) {
  z<-expand.grid(interval=seq_len(input$K),study=input$studies,stringsAsFactors=FALSE)
  z$start<-input$time_breaks[z$interval];z$end<-input$time_breaks[z$interval+1L]
  z$events<-as.vector(t(input$events));z$exposure<-as.vector(t(input$exposure));z
}
