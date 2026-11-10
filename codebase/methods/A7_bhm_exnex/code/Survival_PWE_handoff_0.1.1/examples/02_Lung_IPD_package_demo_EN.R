# Public individual-patient survival CSV -> events/exposure -> posterior S(t).
# Requires installed survborrowpaper and JAGS. Set the working directory to
# this script's folder in RStudio before running (Session > Set Working Directory).
library(survborrowpaper)
out <- file.path(getwd(),'Lung_IPD_results')
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. Public CSV mirror of survival::cancer (the NCCTG lung data).
# Use cancer.csv: the mirror's lung.csv currently does not have the required IPD columns.
# Documentation: https://www.stat.ethz.ch/R-manual/R-devel/library/survival/html/lung.html
url <- 'https://vincentarelbundock.github.io/Rdatasets/csv/survival/cancer.csv'
raw_path <- file.path(getwd(),'lung_raw.csv')
if(!file.exists(raw_path)) download.file(url,raw_path,mode='wb')
raw <- read.csv(raw_path,check.names=FALSE)
stopifnot(all(c('inst','time','status') %in% names(raw)),nrow(raw)==228L)
# One row per person. time is DAYS, status is 1=censored / 2=dead.
# No interval events or exposure columns are present.
print(head(raw));print(table(raw$status,useNA='ifany'))
# Cross-check the downloaded observations against the dataset shipped with survival.
reference <- survival::lung
stopifnot(isTRUE(all.equal(as.matrix(raw[,names(reference)]),as.matrix(reference),check.attributes=FALSE)))

# 2. Explicit cleaning and study labels; preserve original source row IDs.
# Only exclude missing institution/time/status here; unrelated missing covariates
# are retained because this demonstration does not model those covariates.
keep <- complete.cases(raw[,c('inst','time','status')])
excluded <- raw[!keep,,drop=FALSE]
x <- raw[keep,,drop=FALSE]
ipd <- data.frame(id=which(keep),study=paste0('center_',x$inst),
                  time=x$time/365.25,status=x$status)
stopifnot(all(ipd$status %in% c(1,2)),all(ipd$time>=0))
write.csv(ipd,file.path(out,'clean_individual_input.csv'),row.names=FALSE)
write.csv(excluded,file.path(out,'excluded_source_rows.csv'),row.names=FALSE)
print(table(ipd$study))
cat('Retained:',nrow(ipd),'Excluded:',nrow(excluded),'\n')
# Center 1 is a demonstration target, the remaining centers reference groups.
# These are centers in ONE study, not genuine temporally historical trials.
# There is no treatment/control comparison and no adjustment for covariates.

# 3. The PACKAGE computes all interval events and exposure automatically.
# Declare original event codes explicitly; do not recode 1 as an event!
breaks <- c(0,.5,1,1.5,2)
input <- prepare_survival(ipd,target_study='center_1',time_breaks=breaks,
 time_unit='years',data_type='individual',id_col='id',event_value=2,censored_value=1)
# Person i contributes max(0,min(time_i,right)-left) to each interval.
# Events are counted in (left,right]; follow-up beyond 2 years is truncated.
# Export the package-generated matrices in readable long format.
aggregate <- expand.grid(interval=seq_len(input$K),study=input$studies,stringsAsFactors=FALSE)
aggregate$start <- breaks[aggregate$interval]
aggregate$end <- breaks[aggregate$interval+1L]
aggregate$events <- as.vector(t(input$events))
aggregate$exposure <- as.vector(t(input$exposure))
stopifnot(sum(aggregate$events)==sum(ipd$status==2 & ipd$time<=2),
 abs(sum(aggregate$exposure)-sum(pmin(ipd$time,2)))<1e-10)
print(head(aggregate))
write.csv(aggregate,file.path(out,'aggregated_events_exposure.csv'),row.names=FALSE)

# 4. Explicit DEMONSTRATION hyperparameters, not universal defaults or a
# clinically justified prior for every population. Check prior predictions and
# sensitivity before scientific use. Time is in YEARS in these settings.
prior <- survival_prior(initial_mean=0,initial_sd=2,rho_mean=0,rho_sd=1,
 heterogeneity_sd=.5,time_log_mean=log(.25),time_log_sd=.707293)
control <- list(n_chains=4L,n_adapt=3000L,n_burnin=15000L,n_iter=40000L,thin=1L)

# 5. Fit target-only, exchangeable borrowing, and interval-specific EXNEX.
fits <- list()
fits$STRAT <- fit_survival(input,'STRAT',prior,times=breaks[-1],control=control,seed=501)
fits$MAP <- fit_survival(input,'MAP',prior,times=breaks[-1],control=control,seed=501)
# Generic NEX calibration option: fit historical-only predictive model first,
# then FIX NEX centers at predictive log-hazard means. SD=1 and EX prior=.5
# remain explicit user choices. This differs from fixed Fiocco NEX settings.
fits$RMAP <- fit_survival(input,'RMAP',prior,times=breaks[-1],
 nex=list(strategy='historical_mean',sd=1,ex_probability=.5),historical_prior=prior,
 control=control,seed=501)
saveRDS(fits,file.path(out,'fits.rds'))

# 6. Posterior TARGET survival probabilities, not historical survival or HR.
# summary() computes S(t) for each joint posterior draw, then its quantiles.
# There is no known truth for this real dataset, so this is an operational
# example, NOT a bias/coverage validation. No legacy Combined table is needed.
comparison <- do.call(rbind,lapply(fits,summary));rownames(comparison)<-NULL
print(comparison,digits=4)
write.csv(comparison,file.path(out,'survival_method_comparison.csv'),row.names=FALSE)
status <- data.frame(method=names(fits),target_status=vapply(fits,
 function(z)z$diagnostics$target$status,character(1)),historical_status=vapply(fits,
 function(z)if(is.null(z$diagnostics$historical)) NA_character_ else z$diagnostics$historical$status,character(1)))
print(status)
write.csv(status,file.path(out,'diagnostic_status.csv'),row.names=FALSE)
saveRDS(lapply(fits,function(z)z$diagnostics),file.path(out,'diagnostics.rds'))
if(any(!vapply(fits,function(z)isTRUE(z$diagnostics$screen_passed),logical(1)))) warning('Review flagged diagnostics.')
ex <- data.frame(interval=1:input$K,start=head(breaks,-1),end=tail(breaks,-1),
 prior_ex_probability=.5,posterior_ex_probability=as.numeric(fits$RMAP$fit$posterior_ex_probability))
print(ex)
write.csv(ex,file.path(out,'EXNEX_probabilities.csv'),row.names=FALSE)
pdf(file.path(out,'EXNEX_survival.pdf'))
tryCatch(plot(fits$RMAP),finally=dev.off())
saveRDS(list(source_url=url,prior=prior,control=control,breaks=breaks,seed=501,
 target='center_1',nex_strategy='historical_mean'),file.path(out,'settings.rds'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
if(interactive()){View(aggregate);View(comparison)}
cat('Outputs:',normalizePath(out),'\n')
