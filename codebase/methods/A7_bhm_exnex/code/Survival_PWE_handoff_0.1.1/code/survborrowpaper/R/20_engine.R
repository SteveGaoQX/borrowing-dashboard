# Teacher-style engine signature, standalone survival contract (not binary schema).
.pkg_version <- function() tryCatch(as.character(utils::packageVersion('survborrowpaper')),
  error=function(e) '0.1.1-source')
.engine_survival <- function(method,dataset,params,estimand,execution,rules=list()) {
  .paper_assert(is.list(rules)&&length(rules)==0,'Treatment or other decision rules are not implemented in this version')
  .check_named(dataset,c('schema_version','dataset_id','endpoint','target_study','participant_level','provenance'),'dataset')
  .paper_assert(identical(dataset$schema_version,'survival-0.1'),'Unsupported survival dataset version')
  .check_named(dataset$endpoint,c('type','name','censoring','time_unit','population'),'endpoint')
  .paper_assert(identical(dataset$endpoint$type,'survival')&&identical(dataset$endpoint$censoring,'right')&&
    identical(dataset$endpoint$population,'controls_only'),
    'Only single-event right-censored selected control survival is implemented')
  .paper_assert(is.character(dataset$dataset_id)&&length(dataset$dataset_id)==1&&nzchar(dataset$dataset_id),
    'dataset_id required')
  .check_named(params,c('time_breaks','prior','nex','historical_prior'),'params')
  .check_named(estimand,c('quantity','evaluation_times'),'estimand')
  .paper_assert(identical(estimand$quantity,'control_survival'),'Only control_survival estimand is implemented')
  .check_named(execution,c('seed','credible_level','mcmc'),'execution')
  .paper_assert(!is.null(execution$seed)&&!is.null(execution$mcmc),'Explicit seed and mcmc settings required')
  pl<-dataset$participant_level
  .check_named(pl,c('path','format','columns','event_value','censored_value','control_value'),'participant_level')
  .paper_assert(identical(pl$format,'csv'),'participant_level.format must be csv')
  .paper_assert(is.character(pl$path)&&length(pl$path)==1L&&!is.na(pl$path)&&nzchar(pl$path),'CSV path required')
  cols<-.check_named(pl$columns,c('study','time','status','id','entry','arm'),'column mapping')
  .paper_assert(all(c('study','time','status')%in%names(cols)),'Map study/time/status columns explicitly')
  .paper_assert(!is.null(pl$event_value)&&!is.null(pl$censored_value),'Explicit event and censor codes required')
  base_dir<-attr(dataset,'base_dir')
  csv<-pl$path
  if(!grepl('^(/|[A-Za-z]:[/\\\\])',csv)) {
    .paper_assert(!is.null(base_dir),'Set dataset base_dir or use run_survival_envelope with a dataset JSON path')
    csv<-file.path(base_dir,csv)
  }
  .paper_assert(file.exists(csv),'Participant CSV does not exist')
  input<-prepare_survival(csv,dataset$target_study,params$time_breaks,dataset$endpoint$time_unit,
    study_col=cols$study,time_col=cols$time,status_col=cols$status,id_col=cols$id,entry_col=cols$entry,
    event_value=pl$event_value,censored_value=pl$censored_value,arm_col=cols$arm,control_value=pl$control_value)
  level<-if(is.null(execution$credible_level)) .95 else execution$credible_level
  .paper_assert(!is.null(estimand$evaluation_times),'evaluation_times required')
  analysis<-fit_survival(input,method,params$prior,times=estimand$evaluation_times,
    nex=params$nex,historical_prior=params$historical_prior,control=execution$mcmc,
    seed=execution$seed,credible_level=level)
  s<-survival_draws(analysis);alpha<-(1-level)/2
  summarize<-function(v,t,quantity) list(time=t,quantity=quantity,mean=mean(v),
    median=stats::median(v),sd=stats::sd(v),
    interval=list(type='credible',level=level,lower=unname(stats::quantile(v,alpha)),
      upper=unname(stats::quantile(v,1-alpha))),basis='mcmc')
  survival<-lapply(seq_along(analysis$times),function(k) summarize(s[,k],analysis$times[k],'P(T > t)'))
  risk<-lapply(seq_along(analysis$times),function(k) summarize(1-s[,k],analysis$times[k],'P(T <= t)'))
  weight<-if(method=='RMAP') list(definition='interval_specific_EX_probability',
    note='EXNEX component probability, not fraction of historical participants borrowed',
    intervals=lapply(seq_len(input$K),function(k) list(interval=k,start=input$time_breaks[k],end=input$time_breaks[k+1],
      prior=analysis$nex$prior_ex_probability[k],posterior=unname(analysis$fit$posterior_ex_probability[k])))) else NULL
  warning_text<-c('Development implementation; passing MCMC screening is not statistical validation.',
    'Prior ELIR ENE, binary comparison metrics, treatment effects and full-pool anchors are not implemented.')
  if(!analysis$diagnostics$screen_passed) warning_text<-c(warning_text,'MCMC screen needs attention.')
  out<-list(estimates=list(time_unit=input$time_unit,control_survival=survival,control_event_risk=risk),
    decision_probabilities=list(),borrowing=list(prior_ess=list(),weight=weight,comparison=NULL,
      prior_description=paste(analysis$formulation,'; explicit hyperpriors saved in settings.'),
      unavailable_metrics=list('Binary Beta-mixture ELIR ESS and Box tails do not apply to this output.',
        'No global informative-component weight is returned for interval-specific EXNEX.')),
    diagnostics=analysis$diagnostics,warnings=as.list(warning_text),
    engine=list(name='piecewise_exponential_JAGS',package='survborrowpaper',package_version=.pkg_version(),
      `function`=paste0('engine_survival_',tolower(method))),
    settings=list(prior=analysis$fit$prior,nex=analysis$nex,
      historical_prior=if(is.null(analysis$historical)) NULL else analysis$historical$prior,
      time_breaks=input$time_breaks,evaluation_times=analysis$times,credible_level=level,
      mcmc=analysis$fit$control,model_formulation=analysis$formulation),
    input_summary=list(studies=input$studies,target_study=dataset$target_study,K=input$K,
      selection=input$selection,adapter_notes=input$adapter_notes),
    executed_calls=analysis$executed_calls)
  attr(out,'analysis')<-analysis
  attr(out,'csv_hash')<-paste0('sha256:',digest::digest(file=csv,algo='sha256'))
  out
}
engine_survival_map <- function(dataset,params,estimand,execution,rules=list())
  .engine_survival('MAP',dataset,params,estimand,execution,rules)
engine_survival_rmap <- function(dataset,params,estimand,execution,rules=list())
  .engine_survival('RMAP',dataset,params,estimand,execution,rules)
engine_survival_strat <- function(dataset,params,estimand,execution,rules=list())
  .engine_survival('STRAT',dataset,params,estimand,execution,rules)

run_survival_envelope <- function(envelope,dataset,out_path,save_fit=TRUE) {
  envelope_path<-if(is.character(envelope)&&length(envelope)==1) normalizePath(envelope) else NULL
  dataset_path<-if(is.character(dataset)&&length(dataset)==1) normalizePath(dataset) else NULL
  if(!is.null(envelope_path)) envelope<-jsonlite::fromJSON(envelope_path,simplifyVector=TRUE)
  if(!is.null(dataset_path)) {
    dataset<-jsonlite::fromJSON(dataset_path,simplifyVector=TRUE)
    attr(dataset,'base_dir')<-dirname(dataset_path)
  }
  t0<-proc.time()[['elapsed']];warns<-character();analysis<-NULL
  cfg<-envelope$config
  cid<-if(is.character(cfg$config_id)&&length(cfg$config_id)==1) cfg$config_id else 'invalid_config'
  method<-if(is.character(cfg$method_id)&&length(cfg$method_id)==1) cfg$method_id else 'unknown'
  result<-list(schema_version='survival-0.1',config_id=cid,method_id=method,method_version=.pkg_version(),
    status='failed',engine=list(name='none',package='survborrowpaper',package_version=.pkg_version()),
    warnings=list(),provenance=list(R_version=R.version.string,package_versions=as.list(vapply(
      c('rjags','coda','jsonlite','digest'),function(p)as.character(utils::packageVersion(p)),character(1))),
      timestamp=format(Sys.time(),'%Y-%m-%dT%H:%M:%S%z'),executed_on='local'))
  result<-tryCatch(withCallingHandlers({
    .check_named(envelope,c('schema_version','config','estimand','execution','decision_rules'),'envelope')
    .paper_assert(identical(envelope$schema_version,'survival-0.1'),'Unsupported envelope version')
    .check_named(cfg,c('config_id','method_id','params'),'config')
    .paper_assert(grepl('^[A-Za-z0-9_.-]+$',cid),'Invalid config id')
    fun<-switch(method,SURV_MAP=engine_survival_map,SURV_RMAP=engine_survival_rmap,
      SURV_STRAT=engine_survival_strat,stop('Unknown survival method_id'))
    # Empty JSON arrays deserialize as list(), suitable for rules.
    rules<-if(is.null(envelope$decision_rules)) list() else envelope$decision_rules
    payload<-fun(dataset,cfg$params,envelope$estimand,envelope$execution,rules)
    analysis<-attr(payload,'analysis')
    result$status<-'ok'
    for(n in names(payload)) result[[n]]<-payload[[n]]
    ds<-dataset;attr(ds,'base_dir')<-NULL
    result$provenance$data_hash<-paste0('sha256:',digest::digest(list(dataset=ds,csv_hash=attr(payload,'csv_hash')),algo='sha256'))
    result$provenance$config_hash<-paste0('sha256:',digest::digest(envelope,algo='sha256'))
    result$provenance$csv_hash<-attr(payload,'csv_hash')
    result$provenance$hash_definition<-'SHA256 of R-serialized descriptor plus CSV SHA256; configuration uses R serialization. Not dashboard canonical hashing.'
    result$provenance$seed<-envelope$execution$seed
    result$provenance$n_draws<-nrow(analysis$fit$theta_draws)
    result$provenance$validation_status<-'development_not_fully_validated'
    result
  },warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),
    error=function(e){result$status<-'failed';result$error<-conditionMessage(e);result})
  result$warnings<-as.list(unique(c(unlist(result$warnings,use.names=FALSE),warns)))
  result$provenance$runtime_s<-proc.time()[['elapsed']]-t0
  dir.create(dirname(out_path),recursive=TRUE,showWarnings=FALSE)
  if(!is.null(analysis)) {
    utils::write.csv(.aggregate_view(analysis$input),paste0(out_path,'.aggregated.csv'),row.names=FALSE)
    if(isTRUE(save_fit)) saveRDS(analysis,paste0(out_path,'.fit.rds'))
  }
  jsonlite::write_json(result,out_path,auto_unbox=TRUE,pretty=TRUE,null='null',na='null',digits=NA)
  invisible(result)
}
