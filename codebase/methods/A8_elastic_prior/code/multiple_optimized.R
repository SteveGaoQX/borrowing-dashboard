#Elastic MAP implementation completed and numerically checked.
#Includes a documented variance-formula modification, independently calibrated cutoffs,
# and an explicit extension to eight scenarios. Exact published-table reproduction is not established.


# Optimized multiple-historical-study example (EMAP1 and EMAP2).
# Requires LaplacesDemon, R2jags and the separate JAGS application.
# C acceleration uses R's own RNG; set use_native <- FALSE for an R fallback.
#


# Changes distinct from speedups:
# - Calibrate each efficacy cutoff on 10000 baseline-null trials; evaluate on
#   separate seeds and hold the cutoffs fixed across all eight scenarios.
# - Calculate MAP PESS as sig^2/meta_para[2]^2 instead of hardcoding 29.41.
# - Correct nc*var(xc) to (nc-1)*var(xc) in the variance update by default.
#   R var() uses divisor nc-1. Set correct_variance <- FALSE below to preserve
#   the original script's variance formula for source-comparison runs.
#   The original shape (nc+1)/2 is retained: with an independent normal MAP
#   prior on the mean, this implies a variance prior proportional to v^(-3/2).
#   The paper does not fully specify this nuisance-prior choice for EMAP.
# - Retrieve JAGS output by parameter name and use its actual draw count.
#


# The original supplies only scenarios 1-2. Other scenarios shift the same
# four historical datasets, retaining sizes, residuals and study differences.
# The JAGS model is translation equivariant (including its centered hyperprior),
# so shifting its fitted predictive draws is equivalent in distribution to
# refitting the shifted data. The baseline MAP fit is reused for this reason.
# Full model, prior choices, rounding and borrowing quantiles otherwise follow
# the supplied script. This is not a claim of exact published-table reproduction.
#


# Validation run: R 4.3.3, JAGS 4.3.2, R2jags 0.8-9.
# Original-formula/source-cutoff comparison: EMAP1/EMAP2 null 5.10%/5.28%,
# scenario 2 power 91.1%/90.7%. The published values are 5.18%/5.37% and
# 91.0%/90.7%, respectively. Optimized and original retained draws/RNG states
# matched in source-compatible tests; corrected R and C draws also matched.
# Independent quadrature checked corrected posterior probabilities in two cases.
# Corrected full run: cutoff_EMAP1=0.91801, cutoff_EMAP2=0.92331;
# calibration rejection 5% each; independent null rejection 4.34%/4.40%.
# These numbers are reference results, not hardcoded cutoffs or guarantees.
# Calibration and validation both have Monte Carlo uncertainty. Historical
# samples, MAP fitting/approximation, and added-scenario choices also affect
# comparisons with the published table; no single cause is assumed here.

#--------------------------------------------------------------------------------#
# This file includes R code for implementing the Elastic MAP in two arms         #
# superiority trial with multiple historical datasets based on one analysis.     #
# Six original functions are retained, with helpers added below:                 #
# 1) consist_measure() for measuring the congruency between control data and     #
#    multiple historical datasets                                                #
# 2) T_distr() for generating the distribution of congruence measure T in the    #
#    homogeneous case                                                            #
# 3) decide_para() for determining tuning parameter a and b in logistic elastic  #
#    function                                                                    #
# 4) sample_poster() for sampling posterior of mean value for control arm        #
# 5) emap_logistic() for generating operating characteristics of EMAP1, including#
#    probability of claiming efficacy, prior effective sample size               #
# 6) emap_step() for generating operating characteristics of EMAP2, including    #
#    probability of claiming efficacy, prior effective sample size               #
#--------------------------------------------------------------------------------#

library(LaplacesDemon)

# Empirical two-sided predictive probabilities, including ties as in the source.
# Vectorized lookup avoids rescanning all predictive draws for every simulation.
.multiple_pvalues <- function(meta_mean, means) {
  sorted <- sort(meta_mean)
  n <- length(sorted)
  less <- findInterval(means, sorted, left.open=TRUE)
  less_equal <- findInterval(means, sorted)
  2*pmin((n-less)/n, less_equal/n)
}

#-----Function to measuring the congruency between control data and multiple historical datasets--#
# Inputs:
# meta_mean: posterior of mean value obtained from MAP based on historical datasets
# DC: current control data
#
# Outputs:
# Pval:  P value measuring the congruency between control data and multiple historical datasets
consist_measure <- function(meta_mean, DC) {
  Pval <- 2*min(mean(meta_mean>=mean(DC)), mean(meta_mean<=mean(DC)))
  return(list(Pval=Pval))
}

### return KS distribution under homogeneous and heterogeneous ###
# Inputs:
# u: mean value estimated from historical data
# sig: standard deviation estimated from multiple historical datasets
# meta_mean: posterior of mean value obtained from MAP based on historical datasets
# nc: sample size for control arm
# R: number of simulations
T_distr <- function(u, sig, meta_mean, nc, R=50000){
  set.seed(1)
  P  <- numeric(R)
  for (sim in 1:R) {
    DC <- rnorm(nc, u, sig)
    P[sim] <- mean(DC)
  }
  P <- .multiple_pvalues(meta_mean, P)
  return(P)
}

#-----Function to decide tuning parameter a and b in logistic elastic function------------#
# Inputs:
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# u: mean value estimated from historical data
# sig: standard deviation estimated from multiple historical datasets
# meta_mean: posterior of mean value obtained from MAP based on historical datasets
# nc: sample size for control arm
# gamma: clinically highly meaningful difference
# q1: q1th percentile of congruence measure T in the homogeneous case
# q2: q2th percentile of congruence measure T in the heterogeneous case
# small: value of elastic function in the heterogeneous case
# large: value of elastic function in the homogeneous case
# R: number of simulations
#
# Outputs:
# a: tuning parameter in elastic function
# b: tuning parameter in elastic function
decide_para <- function(c, u, sig, meta_mean, nc, gamma, q1, q2, small, large, R=50000){
  set.seed(1)
  mc <- c(u, u + gamma*sig,  u - gamma*sig)
  P  <- matrix(NA, R, length(mc))
  for (sim in 1:R) {
    for (j in 1:length(mc)) {
      DC <- rnorm(nc, mc[j], sig)
      P[sim,j] <- mean(DC)
    }
  }
  P[] <- .multiple_pvalues(meta_mean, as.vector(P))
  T <- -log(P)
  quant1 <- quantile(T[,1], probs = q1)
  quant2 <- quantile(T[,2], probs = q2)
  quant3 <- quantile(T[,3], probs = q2)
  T_homo <- quant1
  T_hete <- min(quant2, quant3)
  b <- log((1-large)*small/((1-small)*large))/((log(T_homo))^c-(log(T_hete))^c)
  a <- log((1-large)/large)-b*(log(T_homo))^c
  return(list(a=a, b=b))
}

#-----Function to sample posterior of mean value for control arm------------#
# Variance-formula discrepancy (derivation, not an explicit paper correction):
# The source uses beta = nc*(var(xc) + (mean(xc)-muc)^2)/2.
# R's var(xc) divides the centered sum of squares by nc-1. Therefore,
# sum((xc-muc)^2) = (nc-1)*var(xc) + nc*(mean(xc)-muc)^2.
# The normal likelihood contributes half this sum to the inverse-gamma scale;
# the source expression contributes an additional var(xc)/2.
# variance_df=nc retains the source formula; variance_df=nc-1 uses the usual
# normal-likelihood residual sum of squares. Both the R and C paths use it.
# Paper Sections 2.2/2.3 describe the normal model and elastic MAP construction,
# and Section 3.3 describes the simulation, but none explicitly specifies this
# EMAP Gibbs update or its complete nuisance prior. Appendix C concerns a
# different joint elastic-prior construction. Thus the change is motivated
# by the likelihood identity above, not a quoted full conditional in the paper.
# This is one possible contributor to output differences, not an established
# explanation of all discrepancies with the published table.
# Inputs:
# xc: control data
# nc: sample size for control arm
# map_para: mean and standard deviation of elastic map prior after discounting historical information
# sim: number of simulated trial
# variance_df: nc-1 for the normal likelihood; nc reproduces the supplied formula
# nburn: number of simulated trial for burn-in process
#
# Outputs:
# muc_post: posterior of mean value for control arm
sample_poster <- function(xc, nc, map_para, sim=20000, nburn=10000, variance_df=nc-1){
  mean_c <- mean(xc)
  var_c <- var(xc)
  D <- map_para[2]^2
  alpha <- (1+nc)/2
  if (!is.null(.multiple_gibbs_native)) {
    muc_post <- .Call(.multiple_gibbs_native, as.double(mean_c), as.double(var_c),
                     as.double(map_para[1]), as.double(D), as.double(nc),
                     as.double(variance_df), as.integer(sim), as.integer(nburn))
    return(list(muc_post=muc_post))
  }
  muc_post <- numeric(sim-nburn)
  muc_ini <- mean_c
  muc <- muc_ini
  for (s in 1:sim) {
    # sample variance from posterior
    beta <- if (variance_df == nc) nc*(var_c + (mean_c-muc)^2)/2 else
      (variance_df*var_c + nc*(mean_c-muc)^2)/2
    sig <- rinvgamma(1, alpha, beta)
    # sample mean from posterior
    mu <- (nc*mean_c*D + sig*map_para[1])/(nc*D + sig)
    var <- sig*D/(nc*D + sig)
    muc <- rnorm(1, mu, sqrt(var))
    if(s > nburn){
      muc_post[s-nburn] <- muc
    }
  }
  return(list(muc_post=muc_post))
}

#-----Function to obtain the operating characteristics of EMAP1-------------------#
# Inputs:
# meta_mean: posterior of mean value obtained from MAP based on historical datasets
# meta_para: mean and standard deviation of map prior
# nc: sample size for control arm
# nt: sample size for treatment arm
# muc: true mean value for control arm
# mut: true mean value for treatment arm
# sigc: true standard deviation for control arm
# sigt: true standard deviation for treatment arm
# a: calibrated parameter obtained from decide_para()
# b: calibrated parameter obtained from decide_para()
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# seed_offset: seed for trial j is seed_offset+j
# map_ess: baseline MAP effective sample size before discounting
# variance_df: residual variance multiplier; nc-1 corrects the likelihood
# verbose: print trial summary
# ntrial: number of simulated trial
#
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
emap_logistic <- function(meta_mean, meta_para, nc, nt, muc, mut, sigc, sigt, a, b, c=1, cutoff, ntrial, seed_offset=100L, map_ess=1/meta_para[2]^2,
                          variance_df=nc-1, verbose=TRUE){
  reject_null <- 0
  ess <- numeric(ntrial)
  posterior_prob <- numeric(ntrial)
  for (trial in 1:ntrial) {
    set.seed(trial+seed_offset)
    # generate control and treatment data
    xc <- rnorm(nc, muc, sigc)
    xt <- rnorm(nt, mut, sigt)
    # posterior for treatment arm
    mut_post <- rst(10000, mean(xt), sqrt(var(xt)/nt), nt-1)
    # measure the congruency between current control data and multiple historical datasets
    T <- -log(consist_measure(meta_mean, xc)$Pval)
    gt <- 1/(1+exp(a + b*log(T)^c)) # obtain g(t)
    if(gt==0) gt <- 0.0001
    # record prior effective sample size
    ess[trial] <- gt*map_ess # PESS is proportional to precision
    # obtain mean and standard deviation of elastic map prior after discounting historical information
    map_para <- c(meta_para[1], meta_para[2]/sqrt(gt))
    # posterior for control arm
    temp <- sample_poster(xc, nc, map_para, variance_df=variance_df)
    muc_post <- temp$muc_post
    # probability that treatment is superior to control
    pp <- mean(mut_post > muc_post)
    posterior_prob[trial] <- pp
    if(pp > cutoff){
      reject_null <- reject_null + 1
    }
  }
  EHSS <- mean(ess)
  prob.rej <- reject_null/ntrial
  if (verbose) {
    cat("probability of claiming efficacy is", prob.rej, "\n")
    cat("prior effective sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  }
  return(list(prob.rej=prob.rej, EHSS=EHSS, posterior_prob=posterior_prob))
}

#-----Function to obtain the operating characteristics of EMAP2 -------------------#
# Inputs:
# T1: q1th percentile of congruence measure T in the homogeneous case
# meta_mean: posterior of mean value obtained from MAP based on historical datasets
# meta_para: mean and standard deviation of map prior
# nc: sample size for control arm
# nt: sample size for treatment arm
# muc: true mean value for control arm
# mut: true mean value for treatment arm
# sigc: true standard deviation for control arm
# sigt: true standard deviation for treatment arm
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# seed_offset: seed for trial j is seed_offset+j
# map_ess: baseline MAP effective sample size before discounting
# variance_df: residual variance multiplier; nc-1 corrects the likelihood
# verbose: print trial summary
# ntrial: number of simulated trial
#
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
emap_step <- function(T1, meta_mean, meta_para, nc, nt, muc, mut, sigc, sigt, cutoff, ntrial, seed_offset=100L, map_ess=1/meta_para[2]^2,
                          variance_df=nc-1, verbose=TRUE){
  reject_null <- 0
  ess <- numeric(ntrial)
  posterior_prob <- numeric(ntrial)
  for (trial in 1:ntrial) {
    set.seed(trial+seed_offset)
    # generate control and treatment data
    xc <- rnorm(nc, muc, sigc)
    xt <- rnorm(nt, mut, sigt)
    # posterior for treatment arm
    mut_post <- rst(10000, mean(xt), sqrt(var(xt)/nt), nt-1)
    # measure the congruency between current control data and multiple historical datasets
    T <- -log(consist_measure(meta_mean, xc)$Pval)
    if(T <= T1){
      gt <- 1
      map_para <- c(meta_para[1], meta_para[2]/sqrt(gt))
      temp <- sample_poster(xc, nc, map_para, variance_df=variance_df)
      muc_post <- temp$muc_post
    }else{
      gt <- 0
      muc_post <- rst(10000, mean(xc), sqrt(var(xc)/nc), nc-1)
    }
    ess[trial] <- gt*map_ess # PESS is proportional to precision
    # probability that treatment is superior to control
    pp <- mean(mut_post > muc_post)
    posterior_prob[trial] <- pp
    if(pp > cutoff){
      reject_null <- reject_null + 1
    }
  }
  EHSS <- mean(ess)
  prob.rej <- reject_null/ntrial
  if (verbose) {
    cat("probability of claiming efficacy is", prob.rej, "\n")
    cat("prior effective sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  }
  return(list(prob.rej=prob.rej, EHSS=EHSS, posterior_prob=posterior_prob))
}

#-----Run settings------------------------------------------------------------#
quick <- FALSE
use_native <- TRUE
# TRUE corrects the variance likelihood term. FALSE preserves the source term;
# cutoff calibration and fitted-PESS calculation remain active in either mode.
correct_variance <- TRUE
ntrial_calibration <- if (quick) 100L else 10000L
ntrial_null <- if (quick) 100L else 10000L
ntrial_other <- if (quick) 100L else 1000L

# Compile once. On Windows this requires Rtools matching the R installation.
.multiple_gibbs_native <- NULL
if (use_native) {
  .multiple_build_dir <- tempfile('multiple_gibbs_')
  dir.create(.multiple_build_dir)
  writeLines(c(
'#include <R.h>',
'#include <Rinternals.h>',
'#include <Rmath.h>',
'#include <R_ext/Random.h>',
'SEXP multiple_gibbs(SEXP mc_, SEXP vc_, SEXP mh_, SEXP D_, SEXP nc_, SEXP df_, SEXP sim_, SEXP burn_) {',
'  double mc=asReal(mc_), vc=asReal(vc_), mh=asReal(mh_), D=asReal(D_);',
'  double nc=asReal(nc_), df=asReal(df_), alpha=(1.0+nc)/2.0, muc=mc;',
'  int sim=asInteger(sim_), burn=asInteger(burn_);',
'  if(sim<burn || burn<0 || D<=0 || nc<=0 || df<=0) error("Invalid Gibbs inputs");',
'  SEXP out=PROTECT(allocVector(REALSXP,sim-burn));',
'  GetRNGstate();',
'  for(int s=0;s<sim;++s) {',
'    double delta=mc-muc;',
'    double beta=(df==nc) ? nc*(vc+delta*delta)/2.0 : (df*vc+nc*(delta*delta))/2.0;',
'    double gam=rgamma(alpha,1.0/beta);',
'    if(gam<1e-300) gam=1e-300;',
'    double sig=1.0/gam;',
'    double mu=(nc*mc*D+sig*mh)/(nc*D+sig);',
'    double var=sig*D/(nc*D+sig);',
'    muc=rnorm(mu,sqrt(var));',
'    if(s>=burn) REAL(out)[s-burn]=muc;',
'  }',
'  PutRNGstate(); UNPROTECT(1); return out;',
'}'
  ),file.path(.multiple_build_dir,'multiple_gibbs.c'))
  .multiple_compile <- function() {
    old <- setwd(.multiple_build_dir)
    on.exit(setwd(old))
    if (.Platform$OS.type == 'windows') {
      command <- file.path(R.home('bin'),'Rcmd.exe')
      args <- c('SHLIB','multiple_gibbs.c')
    } else {
      command <- file.path(R.home('bin'),'R')
      args <- c('CMD','SHLIB','multiple_gibbs.c')
    }
    system2(command,args,stdout=TRUE,stderr=TRUE)
  }
  .multiple_build_log <- tryCatch({
    if (.Platform$OS.type == 'windows' && requireNamespace('pkgbuild',quietly=TRUE))
      pkgbuild::with_build_tools(.multiple_compile()) else .multiple_compile()
  },error=function(e) conditionMessage(e))
  .multiple_dll_file <- file.path(.multiple_build_dir,paste0('multiple_gibbs',.Platform$dynlib.ext))
  if (!file.exists(.multiple_dll_file)) {
    cat(.multiple_build_log,sep='\n')
    stop('C compilation failed; see the log above. Set use_native <- FALSE for the slower R fallback.')
  }
  .multiple_dll <- dyn.load(.multiple_dll_file)
  .multiple_gibbs_native <- getNativeSymbolInfo('multiple_gibbs',.multiple_dll)$address
  cat('Using compiled EMAP Gibbs loop with R random-number generators.\n')
} else cat('Using slower R Gibbs loop.\n')

find_cutoff <- function(posterior_prob, target=0.05) {
  stopifnot(length(posterior_prob)>0, all(is.finite(posterior_prob)),
            all(posterior_prob>=0 & posterior_prob<=1), target>0, target<1)
  unname(quantile(posterior_prob,1-target,type=7))
}
### jags model for MAP
library(R2jags)
model <- function(){
  ## Historical Likelihoods ##
  for (i01 in 1:n01) {
    x01[i01] ~ dnorm(mu01, sig01)
  }
  
  for (i02 in 1:n02) {
    x02[i02] ~ dnorm(mu02, sig02)
  }
  
  for (i03 in 1:n03){
    x03[i03] ~ dnorm(mu03, sig03)
  }
  
  for (i04 in 1:n04) {
    x04[i04] ~ dnorm(mu04, sig04)
  }
  
  ## prior ##
  mu01 ~ dnorm(mu, sig)
  mu02 ~ dnorm(mu, sig)
  mu03 ~ dnorm(mu, sig)
  mu04 ~ dnorm(mu, sig)
  muc ~ dnorm(mu, sig)
  
  #prior for hyperparameter
  mu ~ dnorm(mu.par, 0.01)
  sig ~ dunif(0.01, 100)
  sig01 ~ dunif(0.01, 100)
  sig02 ~ dunif(0.01, 100)
  sig03 ~ dunif(0.01, 100)
  sig04 ~ dunif(0.01, 100)
}

# parameters of interest
jags.params <- c("mu","sig","muc","sig01","sig02","sig03","sig04")
# initial value
jags.inits <- function(){
  list("mu"=mu.par)
}

## genertae multiple hsitorical datasets
set.seed(1)
u0 <- 1
sig <- 1
mu <- round(rnorm(4, u0, 0.1), 2)

set.seed(14767)
# generate historical data1
n01 <- 40
x01 <- rnorm(n01, mu[1], sig)

set.seed(13501)
# generate historical data2
n02 <- 50
x02 <- rnorm(n02, mu[2], sig)

set.seed(4640)
# generate historical data3
n03 <- 45
x03 <- rnorm(n03, mu[3], sig)

set.seed(2968)
# generate historical data4
n04 <- 55
x04 <- rnorm(n04, mu[4], sig)

# Fit the baseline MAP prior once using the supplied JAGS model and settings.
# JAGS dnorm's second argument is PRECISION, not standard deviation.
cat('Fitting the baseline MAP prior with JAGS...\n')
set.seed(1)
mu.par <- (mean(x01)+mean(x02)+mean(x03)+mean(x04))/4
jags.data <- list('n01','x01','n02','x02','n03','x03','n04','x04','mu.par')
invisible(capture.output(jagsfit <- jags(data=jags.data, inits=jags.inits,
  parameters.to.save=jags.params, n.iter=20000, model.file=model)))
invisible(capture.output(jagsfit.upd <- autojags(jagsfit,n.update=100,n.iter=10000)))
map_summary <- jagsfit.upd$BUGSoutput$summary
if (any(!is.finite(map_summary[,'Rhat'])) || any(map_summary[,'Rhat']>1.1))
  stop('MAP chains have not met the source Rhat <= 1.1 criterion; inspect map_summary.')
meta_para_baseline <- as.numeric(round(map_summary['muc',c('mean','sd')],3))
map_muc <- as.numeric(jagsfit.upd$BUGSoutput$sims.list$muc)
stopifnot(length(map_muc)>0L,all(is.finite(map_muc)),meta_para_baseline[2]>0)

nc <- 25
nt <- 50
sigc <- 1
sigt <- 1
variance_df <- if (correct_variance) nc-1 else nc
map_ess <- sig^2/meta_para_baseline[2]^2
cat('MAP mean and SD:',meta_para_baseline,'; MAP PESS:',map_ess,'\n')
cat('Largest MAP Rhat:',max(map_summary[,'Rhat']),'; predictive draws:',length(map_muc),'\n')
cat('Variance update:',if(correct_variance) 'normal-likelihood residual sum of squares' else 'original source formula','\n')

# Predict current-control sample means, as in the supplied code.
set.seed(1)
meta_mean_baseline <- numeric(length(map_muc))
for (s in seq_along(map_muc)) {
  meta_mean_baseline[s] <- mean(rnorm(nc,map_muc[s],sig))
}

cat(if(quick) 'QUICK CHECK' else 'FULL RUN',
    '- calibration:',ntrial_calibration,'null validation:',ntrial_null,
    'other scenarios:',ntrial_other,'\n')
if(quick) cat('Quick mode is an execution check; its cutoffs and rates are noisy.\n')
scenarios <- data.frame(scenario=1:8,
  historical_mean=c(1,1,0.9,1.1,0,-0.2,1.6,2),
  control_mean=rep(1,8), treatment_mean=c(1,1.5,1.5,1.5,1,1,1.5,1.5))
results <- data.frame()
for (scenario in scenarios$scenario) {
  u0 <- scenarios$historical_mean[scenario]
  muc <- scenarios$control_mean[scenario]
  mut <- scenarios$treatment_mean[scenario]
  cat('\n----------------------------------------\n')
  cat('Scenario',scenario,': historical mean =',u0,', control mean =',muc,
      ', treatment mean =',mut,'\n')
  # Translation preserves historical residuals and between-study differences.
  meta_para <- meta_para_baseline+c(u0-1,0)
  meta_mean <- meta_mean_baseline+(u0-1)
  if (scenario != 2L) {
    cat('Calibrating borrowing functions (50000 replicates per setting)...\n')
    para <- decide_para(c=1,u=u0,sig,meta_mean,nc,gamma=1,q1=0.995,q2=0.03,
                        small=0.01,large=0.99,R=50000)
    a <- para$a
    b <- para$b
    P <- T_distr(u=u0,sig,meta_mean,nc,R=50000)
    T1 <- quantile(-log(P),0.99)
    stopifnot(is.finite(a),is.finite(b),is.finite(T1))
  }
  if (scenario == 1L) {
    cat('Calibrating EMAP1 efficacy cutoff under baseline null...\n')
    calibration_EMAP1 <- emap_logistic(meta_mean,meta_para,nc,nt,1,1,sigc,sigt,
      a,b,c=1,cutoff=1,ntrial=ntrial_calibration,seed_offset=1000000L,
      map_ess=map_ess,variance_df=variance_df,verbose=FALSE)
    cutoff_EMAP1 <- find_cutoff(calibration_EMAP1$posterior_prob)
    cat('Calibrating EMAP2 efficacy cutoff under baseline null...\n')
    calibration_EMAP2 <- emap_step(T1,meta_mean,meta_para,nc,nt,1,1,sigc,sigt,
      cutoff=1,ntrial=ntrial_calibration,seed_offset=1000000L,
      map_ess=map_ess,variance_df=variance_df,verbose=FALSE)
    cutoff_EMAP2 <- find_cutoff(calibration_EMAP2$posterior_prob)
    calibration_summary <- data.frame(method=c('EMAP1','EMAP2'),
      cutoff=c(cutoff_EMAP1,cutoff_EMAP2),
      calibration_rejection=c(mean(calibration_EMAP1$posterior_prob>cutoff_EMAP1),
                              mean(calibration_EMAP2$posterior_prob>cutoff_EMAP2)))
    print(calibration_summary,row.names=FALSE)
    cat('These cutoffs remain fixed across all scenarios.\n')
  }
  ntrial <- if(scenario==1L) ntrial_null else ntrial_other
  cat('Evaluation trials:',ntrial,'\nEMAP1\n')
  EMAP1 <- emap_logistic(meta_mean,meta_para,nc,nt,muc,mut,sigc,sigt,a,b,c=1,
    cutoff=cutoff_EMAP1,ntrial=ntrial,map_ess=map_ess,variance_df=variance_df)
  cat('EMAP2\n')
  EMAP2 <- emap_step(T1,meta_mean,meta_para,nc,nt,muc,mut,sigc,sigt,
    cutoff=cutoff_EMAP2,ntrial=ntrial,map_ess=map_ess,variance_df=variance_df)
  results <- rbind(results,data.frame(scenario=scenario,historical_mean=u0,
    control_mean=muc,treatment_mean=mut,ntrial=ntrial,
    EMAP1_percent=100*EMAP1$prob.rej,EMAP1_PESS=EMAP1$EHSS,
    EMAP2_percent=100*EMAP2$prob.rej,EMAP2_PESS=EMAP2$EHSS))
}
cat('\nAll eight scenarios (efficacy percentages):\n')
print(results[,c('scenario','EMAP1_percent','EMAP1_PESS',
                 'EMAP2_percent','EMAP2_PESS')],row.names=FALSE,digits=5)
