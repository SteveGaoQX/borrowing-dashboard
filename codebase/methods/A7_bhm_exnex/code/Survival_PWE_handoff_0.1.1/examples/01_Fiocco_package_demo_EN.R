# Fiocco worked example using the installed survborrowpaper package.
# Requires survborrowpaper 0.1.0/0.1.1, its R dependencies, and system JAGS.
# Run in RStudio from top to bottom. This starts long MCMC fits.
library(survborrowpaper)
print(packageVersion('survborrowpaper'))
out <- file.path(getwd(), 'Fiocco_results_EN')
dir.create(out, recursive=TRUE, showWarnings=FALSE)

# 1. Retrieve data embedded in the installed package, NOT a personal CSV.
# The helper is internal in these development versions.
cfg <- getFromNamespace('fiocco_example_data','survborrowpaper')()
# One row per study/interval: events and total person-years are already known.
# Studies 1-9 are historical; study 10 is the target; 12 intervals over 4 years.
print(head(cfg$data)); print(cfg$time_breaks); print(cfg$priors)
write.csv(cfg$data,file.path(out,'input_aggregate.csv'),row.names=FALSE)

# 2. Validate and arrange the aggregate data for the likelihood.
# r[j,k] ~ Poisson(exposure[j,k] * exp(theta[j,k])).
input <- prepare_survival(cfg$data,cfg$target_study,cfg$time_breaks,
                          cfg$time_unit,data_type='aggregate')
stopifnot(input$K==12L)
control <- list(n_chains=4L,n_adapt=3000L,n_burnin=15000L,n_iter=40000L,thin=1L)

# 3. Fit three methods using the Fiocco-specific settings stored in cfg.
# STRAT uses target data only. MAP uses an exchangeable MAC joint fit;
# MAP updating equivalence requires matching hierarchies and hyperpriors.
# RMAP is this implementation's name for interval-specific EXNEX.
fits <- list()
fits$STRAT <- fit_survival(input,'STRAT',cfg$priors$STRAT,times=1:4,control=control,seed=401)
fits$MAP <- fit_survival(input,'MAP',cfg$priors$MAP,times=1:4,control=control,seed=201)
# Use fixed Fiocco NEX means, NOT historical_mean calibration.
fits$RMAP <- fit_survival(input,'RMAP',cfg$priors$EXNEX,times=1:4,
  nex=list(strategy='explicit',mean=cfg$nex_mean,sd=cfg$nex_sd,ex_probability=.5),
  control=control,seed=300)
saveRDS(fits,file.path(out,'fits.rds'))

# 4. Direct posterior summaries: compute S(t) for EACH joint posterior draw,
# S_m(t)=exp(-sum_k d_k(t)*exp(theta_mk)), then take quantiles of S_m(t).
# The lower/upper columns are pointwise equal-tail 95% credible intervals.
direct <- do.call(rbind,lapply(fits,summary)); rownames(direct)<-NULL
print(direct)
write.csv(direct,file.path(out,'direct_posterior_summary.csv'),row.names=FALSE)
status <- data.frame(method=names(fits),status=vapply(fits,
  function(x)x$diagnostics$target$status,character(1)))
print(status);write.csv(status,file.path(out,'diagnostic_status.csv'),row.names=FALSE)
# Passing a sampling screen is NOT full statistical validation.
saveRDS(lapply(fits,function(x)x$diagnostics),file.path(out,'diagnostics.rds'))
if(any(status$status!='screen_passed_not_validation')) warning('Review flagged diagnostics.')
ex <- data.frame(interval=1:12,start=head(cfg$time_breaks,-1),end=tail(cfg$time_breaks,-1),
  posterior_ex_probability=as.numeric(fits$RMAP$fit$posterior_ex_probability))
write.csv(ex,file.path(out,'EXNEX_probabilities.csv'),row.names=FALSE)

# 5. Legacy Combined endpoints: SAME fit, different post-processing.
# First obtain marginal theta quantiles L_k=q.025(theta_k), U_k=q.975(theta_k).
# Combined lower=exp(-sum d_k*exp(U_k)); upper=exp(-sum d_k*exp(L_k)).
# These separate endpoints need not co-occur in a joint posterior draw.
# They are NOT equal-tail 95% intervals of S(t). The author's exact reporting
# algorithm remains unconfirmed. Numerical similarity alone is not proof of
# reproduction. Do not select an interval algorithm merely to match a paper.
combined <- getFromNamespace('combined_survival_endpoints','survborrowpaper')
labels <- c(MAP='EX',RMAP='EXNEX',STRAT='STRAT')
comparison <- do.call(rbind,lapply(names(labels),function(m){
  sm<-summary(fits[[m]]); co<-combined(fits[[m]]$fit,1:4)
  data.frame(Model=unname(labels[m]),Year=sm$time,Median=sm$median,
    Combined_Lower=co$combined_lower,Combined_Upper=co$combined_upper)
}))
# Reference values enter ONLY this comparison, never the fitting process.
# This audits annual survival entries, not every quantity in Table 2.
paper <- data.frame(Model=rep(c('EX','EXNEX','STRAT'),each=4),Year=rep(1:4,3),
 Paper_Median=c(.72,.50,.43,.41,.74,.53,.45,.44,.75,.54,.47,.44),
 Paper_Lower=c(.57,.31,.22,.19,.59,.31,.22,.20,.60,.32,.23,.20),
 Paper_Upper=c(.86,.71,.67,.67,.86,.75,.71,.71,.87,.77,.73,.71))
comparison <- merge(comparison,paper,by=c('Model','Year'),sort=FALSE)
comparison <- comparison[order(match(comparison$Model,c('EX','EXNEX','STRAT')),comparison$Year),]
rownames(comparison)<-NULL
print(comparison,digits=3)
write.csv(comparison,file.path(out,'Table2_combined_comparison.csv'),row.names=FALSE)
pdf(file.path(out,'EXNEX_survival.pdf'))
tryCatch(plot(fits$RMAP),finally=dev.off())
saveRDS(list(cfg=cfg,control=control,seeds=c(STRAT=401,MAP=201,RMAP=300)),file.path(out,'settings.rds'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
if(interactive()){View(direct);View(comparison)}
cat('Outputs:',normalizePath(out),'\n')
