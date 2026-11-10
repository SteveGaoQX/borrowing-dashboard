# Reproduction fixture through the SAME public API as new datasets.
fiocco_paper_inputs <- function() {
  cfg<-fiocco_example_data()
  common<-list(rho_mean=0,rho_sd=1,heterogeneity_sd=.5,
    time_log_mean=-1.386294,time_log_sd=.707293,discount=c(0,1))
  map_prior<-c(list(initial_mean=-1.1711,initial_sd=1),common)
  strat_prior<-c(list(initial_mean=0,initial_sd=10),common)
  paper<-data.frame(Model=rep(c('EX','EXNEX','STRAT'),each=4),Year=rep(1:4,3),
    Paper_Median=c(.72,.50,.43,.41,.74,.53,.45,.44,.75,.54,.47,.44),
    Paper_Lower=c(.57,.31,.22,.19,.59,.31,.22,.20,.60,.32,.23,.20),
    Paper_Upper=c(.86,.71,.67,.67,.86,.75,.71,.71,.87,.77,.73,.71))
  list(data=cfg$data,time_breaks=cfg$time_breaks,target_study='10',time_unit='years',times=1:4,
    hyperparameters=list(MAP=map_prior,RMAP=map_prior,STRAT=strat_prior),
    nex=list(strategy='explicit',mean=cfg$nex_mean,sd=1,ex_probability=.5),
    public_seeds=c(MAP=201L,RMAP=300L,STRAT=401L),paper_yearly=paper,
    notes=c('Input is published aggregate counts/exposure, not individual patient records.',
      'RMAP uses the fixed NEX means in Appendix B.3.2; no historical_mean calibration.',
      'Public RMAP seed 300 produces target-fit JAGS seed 301.',
      'Annual rows only: median survival and ENE are not reproduced by this helper.'))
}
run_fiocco_package <- function(output_dir='Fiocco_package_results',
    control=list(n_chains=3L,n_adapt=1000L,n_burnin=8000L,n_iter=8000L,thin=1L)) {
  if(dir.exists(output_dir)&&length(list.files(output_dir,all.files=TRUE,no..=TRUE)))
    stop('Choose a new empty output_dir; previous results will not be overwritten')
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  cfg<-fiocco_paper_inputs()
  input<-prepare_survival(cfg$data,cfg$target_study,cfg$time_breaks,cfg$time_unit,data_type='aggregate')
  utils::write.csv(cfg$data,file.path(output_dir,'Fiocco_input.csv'),row.names=FALSE)
  saveRDS(cfg,file.path(output_dir,'Fiocco_settings.rds'))
  fits<-list();rows<-list();diags<-list()
  for(m in c('MAP','RMAP','STRAT')) {
    message('Fiocco public API method: ',m)
    fit<-fit_survival(input,method=m,prior=cfg$hyperparameters[[m]],times=cfg$times,
      nex=if(m=='RMAP')cfg$nex else NULL,control=control,seed=cfg$public_seeds[[m]])
    fits[[m]]<-fit
    saveRDS(fit,file.path(output_dir,paste0(m,'_fit.rds')))
    sm<-summary(fit)
    co<-combined_survival_endpoints(fit$fit,cfg$times)
    rows[[m]]<-data.frame(Model=switch(m,MAP='EX',RMAP='EXNEX',STRAT='STRAT'),
      Year=sm$time,Median=sm$median,Direct_Lower=sm$lower,Direct_Upper=sm$upper,
      Combined_Lower=co$combined_lower,Combined_Upper=co$combined_upper,
      Diagnostic_status=sm$diagnostic_status)
    dg<-fit$diagnostics$target$parameters;dg$Model<-m;diags[[m]]<-dg
  }
  cmp<-merge(do.call(rbind,rows),cfg$paper_yearly,by=c('Model','Year'),sort=FALSE)
  cmp<-cmp[order(match(cmp$Model,c('EX','EXNEX','STRAT')),cmp$Year),];rownames(cmp)<-NULL
  cmp$Median_Difference<-cmp$Median-cmp$Paper_Median
  cmp$Combined_Lower_Difference<-cmp$Combined_Lower-cmp$Paper_Lower
  cmp$Combined_Upper_Difference<-cmp$Combined_Upper-cmp$Paper_Upper
  cmp$Median_matches_paper_2dp<-round(cmp$Median,2)==cmp$Paper_Median
  cmp$Combined_Lower_matches_paper_2dp<-round(cmp$Combined_Lower,2)==cmp$Paper_Lower
  cmp$Combined_Upper_matches_paper_2dp<-round(cmp$Combined_Upper,2)==cmp$Paper_Upper
  display<-cmp[,c('Model','Year','Median','Combined_Lower','Combined_Upper',
    'Paper_Median','Paper_Lower','Paper_Upper','Diagnostic_status')]
  utils::write.csv(display,file.path(output_dir,'Table2_combined_vs_paper.csv'),row.names=FALSE)
  utils::write.csv(cmp,file.path(output_dir,'Table2_full_audit.csv'),row.names=FALSE)
  utils::write.csv(do.call(rbind,diags),file.path(output_dir,'MCMC_diagnostics.csv'),row.names=FALSE)
  utils::write.csv(data.frame(interval=seq_len(input$K),start=head(input$time_breaks,-1),
    end=tail(input$time_breaks,-1),prior_EX=.5,
    posterior_EX=as.numeric(fits$RMAP$fit$posterior_ex_probability)),
    file.path(output_dir,'EXNEX_probabilities.csv'),row.names=FALSE)
  note<-c(cfg$notes,'Combined endpoints are the prior project reporting calculation, not established posterior credible intervals or a confirmed author algorithm.',
    'Two-decimal agreement is reported descriptively, not used to tune seeds or certify reproduction.')
  writeLines(c(note,capture.output(sessionInfo())),file.path(output_dir,'run_notes.txt'))
  ans<-list(fits=fits,comparison=display,audit=cmp,input=input,settings=cfg,
    diagnostic_status=vapply(fits,function(z)if(z$diagnostics$screen_passed)'screen_passed_not_validation' else 'needs_attention',character(1)),notes=note)
  saveRDS(ans,file.path(output_dir,'Fiocco_package_results.rds'))
  print(display,digits=3,row.names=FALSE)
  print(ans$diagnostic_status)
  invisible(ans)
}
