# Optimized survival example: same posterior formulas, R RNG, seeds and counts.
# Source repairs (separate from acceleration):
# 1. Replace undefined global n0 with length(yh) in disagreement statistics.
# 2. EP2 no-borrowing branch passes its current csdel/cse/tsdel/tse values.
# Efficacy cutoffs are calibrated separately for EP1/EP2 under scenario 1.
# The original theta_post > 1 rule and posterior computations are retained.
# These source repairs do not establish reproduction of the published table.
#
# Validation and reproducibility note
# Status: method implemented and checked; efficacy cutoffs recalibrated;
# published numerical results not exactly reproduced.
# The posterior updates were checked against the supplement's survival model.
# Gibbs probabilities agreed closely with independent numerical integration
# in three test cases. The native loop also matched R draws and RNG states
# in the tested cases; these checks are not an exhaustive correctness proof.
#
# Use rpexp() from the installed msm package. Do not substitute an older
# generator merely to match published numbers. msm 1.7 changed rpexp(), so
# identical seeds can produce different historical and current trial samples:
# https://chjackson.github.io/msm/news/index.html
# The historical dataset is fixed across trials within each scenario; changing
# that dataset can systematically change the null rejection rate and cutoff.
# Tests with the older generator explain the major discrepancy with the
# supplied cutoff 0.922, but the authors' calibration environment is unconfirmed.
# The exact historical samples for scenarios 3-8 are also unavailable.
#
# In full mode, calibrate EP1 and EP2 separately with 10000 baseline-null
# trials, then keep those cutoffs fixed across all eight scenarios. Validate
# scenario 1 with 10000 separate trials; use 1000 trials for each other scenario.
# A validation run using R 4.3.3 and the msm 1.8.2 rpexp source produced cutoff
# 0.9708 for both methods, 4.99% calibration rejection, and 4.54% independent
# null rejection. These are reference results, NOT hardcoded cutoff values.
# Finite calibration and evaluation samples need not give exactly 5% rejection.
# The script computes fresh cutoffs in the user's installed environment.

#--------------------------------------------------------------------------------#
# This file includes R code for implementing the Elastic Prior                   #
# in two arms superiority trial with survival endpoints based on one analysis.   #
# Eight functions are included:                                                  #
# 1) get_lam() for obtaining the maximum likelihood estimation of hazards for      #
#    piecewise exponential model                                                 #
# 2) T_distr() for generating the distribution of congruence measure T in the    #
#    homogeneous case                                                            #
# 3) decide_para() for determining tuning parameter a and b in logistic elastic  #
#     function                                                                   #
# 4) get_post() for sampling posterior of hazard ratio theta=exp(beta) when      #
#    borrowing information from historical data                                  #
# 5) get_post_np() for sampling posterior of hazard ratio theta=exp(beta) when   #
#    ignoring historical data                                                    #
# 6) survival_logistic_elastic() for generating operating characteristics of EP1,#
#    including probability of claiming efficacy, prior effective sample size     #
# 7) survival_step_elastic() for generating operating characteristics of EP2,    #
#    including probability of claiming efficacy, prior effective sample size     #
# 8) find_cutoff() for calibrating the efficacy threshold from null simulations   #
#--------------------------------------------------------------------------------#


library(nph)
library(msm)

# Fast unweighted log-rank statistic for this script's UNCENSORED event times.
# Group 0 is current control, group 1 is historical, as in nph::logrank.test.
# Ties are grouped before computing risk counts and hypergeometric variance.
.survival_T <- function(yh, yc) {
  y <- c(yh,yc)
  control <- c(rep(FALSE,length(yh)),rep(TRUE,length(yc)))
  ord <- order(y)
  times <- y[ord]
  group_id <- cumsum(c(TRUE,diff(times)!=0))
  events <- tabulate(group_id)
  events_c <- tabulate(group_id[control[ord]],nbins=length(events))
  events_h <- events-events_c
  risk_c <- rev(cumsum(rev(events_c)))
  risk_h <- rev(cumsum(rev(events_h)))
  keep <- risk_c>0 & risk_h>0
  risk_c <- risk_c[keep]; risk_h <- risk_h[keep]
  events <- events[keep]; events_c <- events_c[keep]
  risk <- risk_c+risk_h
  expected <- events*risk_c/risk
  variance <- risk_c*events*risk_h*(risk-events)/(risk^2*(risk-1))
  z <- sum(events_c-expected)/sqrt(sum(variance))
  max(length(yh),length(yc))^(-1/4)*abs(z)
}

### return the maximum likelihood estimation of hazards for historical data ###
# Inputs:
# yh: historical data
# t.part: partition time
# n.part: number of subintervals for time
get_lam <- function(yh, t.part, n.part){
  lam_est <- NULL
  for (i in 1:n.part) {
    if(i==1){
      temp1 <- which(yh < t.part[i+1]) 
      temp2 <- which(yh >= t.part[i+1])
      lam_est <- c(lam_est, length(temp1)/(sum(yh[temp1])+t.part[i+1]*length(temp2)))
    }else if(i==n.part){
      temp <- which(yh >= t.part[i]) 
      lam_est <- c(lam_est, length(temp)/sum(yh[temp]-t.part[i]))
    }else{
      temp1 <- which(yh >= t.part[i] & yh < t.part[i+1])
      temp2 <- which(yh >= t.part[i+1])
      lam_est <- c(lam_est, length(temp1)/(sum(yh[temp1]-t.part[i])+(t.part[i+1]-t.part[i])*length(temp2)))
    }
  }
  return(lam_est)
}

### return distribution of congruence measure T in the homogeneous case ###
# Inputs:
# yh: historical data
# lam_est: maximum lkelihood estimation of hazards for historical data, obtainded by get_lam()
# nc: sample size for control arm
# t.part: partition time
# R: number of simulations
T_distr <- function(yh, lam_est, nc, t.part, R=50000){
  set.seed(1)
  t <- numeric(R)
  for (i in 1:R) {
    yc <- rpexp(n = nc, lam_est, t.part)
    t[i] <- .survival_T(yh,yc)
  }
  return(t)
}

#-----Function to decide tuning parameter a and b in logistic elastic function------------#
# Inputs:
# yh: historical data
# lam_est: maximum lkelihood estimation of hazards for historical data
# hr: clinically highly meaningful hazard ratio
# nc: sample size for control arm
# t.part: partition time
# q1: q1th percentile of congruence measure T in the homogeneous case
# q2: q2th percentile of congruence measure T in the heterogeneous case
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# large: value of elastic function in the homogeneous case
# small: value of elastic function in the heterogeneous case
# R: the number of simulation
# 
# Outputs:
# a: tuning parameter in elastic function 
# b: tuning parameter in elastic function
decide_para <- function(yh, lam_est, hr, nc, t.part, q1, q2, c=1, large=0.99, small=0.01, R=50000){
  set.seed(1)
  lam <- rbind(lam_est, hr*lam_est,  lam_est/hr)
  t <- matrix(NA, R, dim(lam)[1])
  for (i in 1:R) {
    for (j in 1:dim(lam)[1]) {
      yc <- rpexp(n = nc, lam[j,], t.part)
      t[i,j] <- .survival_T(yh,yc)
    }
  }
  quant1 <- quantile(t[,1], q1)
  quant2 <- quantile(t[,2], q2)
  quant3 <- quantile(t[,3], q2)
  t_homo <- quant1
  t_hete <- min(quant2, quant3)
  b <- log((1-large)*small/((1-small)*large))/((log(t_homo))^c-(log(t_hete))^c)
  a <- log((1-large)/large)-b*(log(t_homo))^c
  return(list(a=a, b=b))
}

#-----Function to obtain the posterior of hazard ratio theta=exp(beta) when borrowing information from historical data ------------#
# Inputs:
# gt: value of elastic function at current congruence measure t between historical and control data
# hsum_del: number of observations in each interval for historical data
# hsum_e: sum of observed time in each interval for historical data
# csum_del: number of observations in each interval for control data
# csum_e: sum of observed time in each interval  for control data
# tsum_del: number of observations in each interval for treatment data
# tsum_e: sum of observed time in each interval for treatment data
# alpha: hyperparameter 1 of Gamma prior for hazard in each interval
# beta: hyperparameter 3 of Gamma prior for hazard in each interval
# a0: hyperparameter 1 of Gamma prior for hazard ration theta=exp(beta)
# b0: hyperparameter 2 of Gamma prior for hazard ration theta=exp(beta)
# sim: number of simulated trial
# nburn: number of simulated trial in burn-in process
# 
# Outputs:
# theta_post: posterior of hazard ratio theta=exp(beta)
get_post <- function(gt, hsum_del, hsum_e, csum_del, csum_e, tsum_del, tsum_e, alpha, beta, a0, b0, sim=20000, nburn=10000){
  # lam_post <- matrix(NA, sim-nburn, length(csum_del))
  theta_post <- rep(NA, sim-nburn)
  theta <- 1
  lam_a <- (alpha + hsum_del)*gt + csum_del + tsum_del
  theta_a <- a0 + sum(tsum_del)
  # Fixed rates need not be recomputed on every Gibbs iteration.
  lam_base <- (beta + hsum_e)*gt + csum_e
  if (!is.null(.survival_gibbs_native)) {
    return(.Call(.survival_gibbs_native, as.double(lam_a), as.double(lam_base),
                 as.double(tsum_e), as.double(theta_a), as.double(b0),
                 as.integer(sim), as.integer(nburn)))
  }
  for (s in 1:sim){
    lam_b <- lam_base + theta*tsum_e
    lam <- sapply(1:length(lam_a), function(x) rgamma(1, lam_a[x], lam_b[x]))
    theta_b <- b0 + sum(lam*tsum_e)
    theta <- rgamma(1, theta_a, theta_b)
    if(s > nburn){
      # lam_post[s-nburn,] <- lam
      theta_post[s-nburn] <- theta
    }
  }
  # return(list(lam_post=lam_post, theta_post=theta_post))
  return(theta_post=theta_post)
}

#-----Function to obtain the posterior of hazard ratio theta=exp(beta) when ignoring historical data ------------#
# Inputs:
# csum_del: number of observations in each interval for control data
# csum_e: sum of observed time in each interval  for control data
# tsum_del: number of observations in each interval for treatment data
# tsum_e: sum of observed time in each interval for treatment data
# alpha: hyperparameter 1 of Gamma prior for hazard in each interval
# beta: hyperparameter 3 of Gamma prior for hazard in each interval
# a0: hyperparameter 1 of Gamma prior for hazard ration theta=exp(beta)
# b0: hyperparameter 2 of Gamma prior for hazard ration theta=exp(beta)
# sim: number of simulated trial
# nburn: number of simulated trial in burn-in process
# 
# Outputs:
# theta_post: posterior of hazard ratio theta=exp(beta)
get_post_np <- function(csum_del, csum_e, tsum_del, tsum_e, alpha, beta, a0, b0, sim=20000, nburn=10000){
  # lam_post <- matrix(NA, sim-nburn, length(csum_del))
  theta_post <- rep(NA, sim-nburn)
  theta <- 1
  lam_a <- alpha + csum_del + tsum_del
  theta_a <- a0 + sum(tsum_del)
  # Fixed rates need not be recomputed on every Gibbs iteration.
  lam_base <- beta + csum_e
  if (!is.null(.survival_gibbs_native)) {
    return(.Call(.survival_gibbs_native, as.double(lam_a), as.double(lam_base),
                 as.double(tsum_e), as.double(theta_a), as.double(b0),
                 as.integer(sim), as.integer(nburn)))
  }
  for (s in 1:sim){
    lam_b <- lam_base + theta*tsum_e
    lam <- rgamma(length(lam_a), lam_a, lam_b) # check?
    theta_b <- b0 + sum(lam*tsum_e)
    theta <- rgamma(1, theta_a, theta_b)
    if(s > nburn){
      # lam_post[s-nburn,] <- lam
      theta_post[s-nburn] <- theta
    }
  }
  #return(list(lam_post=lam_post, theta_post=theta_post))
  return(theta_post=theta_post)
}

#-----Function to obtain the operating characteristics of EP1-------------------#
# Inputs:
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# nc: sample size for control arm
# nt: sample size for treatment arm
# lam_c: true hazards for control arm
# lam_t: true hazards for treatment arm
# yh: historical data
# t.part: partition time
# n.part: number of subintervals for time
# alpha: hyperparameter 1 of Gamma prior for hazard in each interval
# beta: hyperparameter 3 of Gamma prior for hazard in each interval
# a0: hyperparameter 1 of Gamma prior for hazard ration theta=exp(beta)
# b0: hyperparameter 2 of Gamma prior for hazard ration theta=exp(beta)
# a: calibrated parameter obtained from decide_para()
# b: calibrated parameter obtained from decide_para()
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# ntrial: number of simulated trial
# seed_offset: trial seeds are seed_offset + trial; use separate calibration seeds
# verbose: print operating characteristics when TRUE
# 
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
# posterior_prob: posterior efficacy probability for each trial (invisible list)
survival_logistic_elastic <- function(cutoff, nc, nt, lam_c, lam_t, yh, t.part, n.part, alpha, beta, a0, b0, a, b, c, ntrial, seed_offset=100L, verbose=TRUE){
  get.del.e <- function(y, t.part){
    sum_e <- sum_del <- NULL
    n.part <- length(t.part)
    for (i in 1:n.part) {
      if(i==1){
        sum_del <- c(sum_del, length(y[y<t.part[i+1]]))
        temp <- sum(sapply(1:length(y), function(x) ifelse(y[x]>=t.part[i+1], t.part[i+1], y[x])))
        sum_e <- c(sum_e, temp )
      }else if(i==n.part){
        sum_del <- c(sum_del, length(y[y>=t.part[i]]))
        temp <- sum(sapply(1:length(y), function(x) ifelse(y[x]>=t.part[i], y[x]-t.part[i], 0)))
        sum_e <- c(sum_e, temp )
      }else{
        temp1 <- y[y>=t.part[i]&y<t.part[i+1]]
        temp2 <- y[y>=t.part[i+1]]
        sum_del <- c(sum_del, length(temp1))
        temp <- length(temp2)*(t.part[i+1]-t.part[i]) + sum(temp1-t.part[i])
        sum_e <- c(sum_e, temp )
      }
    }
    return(list(sum_del=sum_del, sum_e=sum_e))
  }
  
  rej_null <- 0
  ess <- numeric(ntrial)
  posterior_prob <- numeric(ntrial)
  for (trial in 1:ntrial) {
    set.seed(trial+seed_offset)
    yc <- rpexp(n = nc, lam_c, t.part)
    yt <- rpexp(n = nt, lam_t, t.part)
    T <- .survival_T(yh,yc)
    gt <- 1/(1 + exp(a + b*(log(T))^c))
    if(gt == 0) gt <- 0.00001
    # record prior effective sample size
    ess[trial] <- gt*length(yh)
    
    temp1 <- get.del.e(yh, t.part)
    hsum_del <- temp1$sum_del
    hsum_e <- temp1$sum_e
    temp2 <- get.del.e(yc, t.part)
    csum_del <- temp2$sum_del
    csum_e <- temp2$sum_e
    temp3 <- get.del.e(yt, t.part)
    tsum_del <- temp3$sum_del
    tsum_e <- temp3$sum_e
    theta_post <- get_post(gt, hsum_del, hsum_e, csum_del, csum_e, tsum_del, tsum_e, alpha, beta, a0, b0, sim=20000, nburn=10000)
    posterior_prob[trial] <- mean(theta_post > 1)
    if(posterior_prob[trial] > cutoff){
      rej_null <- rej_null + 1
    }
  }
  EHSS <- mean(ess)
  prob.rej <- rej_null/ntrial
  if (verbose) {
    cat("probability of claiming efficacy is", prob.rej, "\n")
    cat("effective historical sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  }
  invisible(list(prob.rej=prob.rej, EHSS=EHSS, posterior_prob=posterior_prob))
}

#-----Function to obtain the operating characteristics of EP2 -------------------#
# Inputs:
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# T1: q1th percentile of congruence measure T in the homogeneous case
# nc: sample size for control arm
# nt: sample size for treatment arm
# yh: historical data
# lam_c: true hazards for control arm
# lam_t: true hazards for treatment arm
# t.part: partition time
# n.part: number of subintervals for time
# a0: hyperparameter 1 of Gamma prior for hazard ration theta=exp(beta)
# b0: hyperparameter 2 of Gamma prior for hazard ration theta=exp(beta)
# alpha: hyperparameter 1 of Gamma prior for hazard in each interval
# beta: hyperparameter 3 of Gamma prior for hazard in each interval
# ntrial: number of simulated trial
# seed_offset: trial seeds are seed_offset + trial; use separate calibration seeds
# verbose: print operating characteristics when TRUE
# 
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
# posterior_prob: posterior efficacy probability for each trial (invisible list)
survival_step_elastic <- function(cutoff, T1, nc, nt, yh, lam_c, lam_t, t.part, n.part, a0, b0, alpha, beta, ntrial, seed_offset=100L, verbose=TRUE) {
  get.del.e <- function(y, t.part){
    sum_e <- sum_del <- NULL
    n.part <- length(t.part)
    for (i in 1:n.part) {
      if(i==1){
        sum_del <- c(sum_del, length(y[y<t.part[i+1]]))
        temp <- sum(sapply(1:length(y), function(x) ifelse(y[x]>=t.part[i+1], t.part[i+1], y[x])))
        sum_e <- c(sum_e, temp )
      }else if(i==n.part){
        sum_del <- c(sum_del, length(y[y>=t.part[i]]))
        temp <- sum(sapply(1:length(y), function(x) ifelse(y[x]>=t.part[i], y[x]-t.part[i], 0)))
        sum_e <- c(sum_e, temp )
      }else{
        temp1 <- y[y>=t.part[i]&y<t.part[i+1]]
        temp2 <- y[y>=t.part[i+1]]
        sum_del <- c(sum_del, length(temp1))
        temp <- length(temp2)*(t.part[i+1]-t.part[i]) + sum(temp1-t.part[i])
        sum_e <- c(sum_e, temp )
      }
    }
    return(list(sum_del=sum_del, sum_e=sum_e))
  }
  
  rej_null <- 0
  ess <- numeric(ntrial)
  posterior_prob <- numeric(ntrial)
  for (trial in 1:ntrial) {
    set.seed(trial+seed_offset)
    yc <- rpexp(n = nc, lam_c, t.part)
    yt <- rpexp(n = nt, lam_t, t.part)
    T <- .survival_T(yh,yc)
    
    if(T <= T1){
      gt <- 1
      temp1 <- get.del.e(yh, t.part)
      hsum_del <- temp1$sum_del
      hsum_e <- temp1$sum_e
      temp2 <- get.del.e(yc, t.part)
      csum_del <- temp2$sum_del
      csum_e <- temp2$sum_e
      temp3 <- get.del.e(yt, t.part)
      tsum_del <- temp3$sum_del
      tsum_e <- temp3$sum_e
      theta_post <- get_post(gt, hsum_del, hsum_e, csum_del, csum_e, tsum_del, tsum_e, alpha, beta, a0, b0, sim=20000, nburn=10000)
    }else{
      gt <- 0
      temp1 <- get.del.e(yc, t.part)
      csdel <- temp1$sum_del
      cse <- temp1$sum_e
      temp2 <- get.del.e(yt, t.part)
      tsdel <- temp2$sum_del
      tse <- temp2$sum_e
      theta_post <- get_post_np(csdel, cse, tsdel, tse, alpha, beta, a0, b0, sim=20000, nburn=10000)
    }
    # record prior effective sample size
    ess[trial] <- gt*length(yh)
    posterior_prob[trial] <- mean(theta_post > 1)
    if(posterior_prob[trial] > cutoff){
      rej_null <- rej_null + 1
    }
  }
  EHSS <- mean(ess)
  prob.rej <- rej_null/ntrial
  if (verbose) {
    cat("probability of claiming efficacy is", prob.rej, "\n")
    cat("effective historical sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  }
  invisible(list(prob.rej=prob.rej, EHSS=EHSS, posterior_prob=posterior_prob))
}

# Calibrate C so approximately target of the null posterior probabilities exceed C.
# Type 7 matches R's default quantile; finite MCMC draws can create ties.
find_cutoff <- function(posterior_prob, target=0.05) {
  stopifnot(length(posterior_prob)>0, all(is.finite(posterior_prob)),
            all(posterior_prob>=0 & posterior_prob<=1), target>0, target<1)
  unname(quantile(posterior_prob, probs=1-target, type=7))
}

#-----Execution settings and native compilation-------------------------------#
quick <- FALSE
use_native <- TRUE
ntrial_calibration <- if (quick) 100L else 10000L
ntrial_null <- if (quick) 100L else 10000L
ntrial_power <- if (quick) 100L else 1000L

# Rtools is needed on Windows. Compile in a temporary working directory,
# using filenames without absolute Windows paths in the make command.
.survival_gibbs_native <- NULL
if (use_native) {
  .survival_build_dir <- tempfile("survival_gibbs_")
  dir.create(.survival_build_dir)
  writeLines(c(
'#include <R.h>',
'#include <Rinternals.h>',
'#include <Rmath.h>',
'#include <R_ext/Random.h>',
'SEXP survival_gibbs(SEXP shapes_, SEXP bases_, SEXP exposure_, SEXP shape_, SEXP b0_, SEXP sim_, SEXP burn_) {',
'  int k=LENGTH(shapes_), sim=asInteger(sim_), burn=asInteger(burn_);',
'  if(k<1 || LENGTH(bases_)!=k || LENGTH(exposure_)!=k || burn<0 || sim<burn) error("Invalid Gibbs inputs");',
'  double *shapes=REAL(shapes_), *bases=REAL(bases_), *exposure=REAL(exposure_);',
'  double theta=1.0, theta_a=asReal(shape_), b0=asReal(b0_);',
'  SEXP out=PROTECT(allocVector(REALSXP,sim-burn));',
'  GetRNGstate();',
'  for(int s=0;s<sim;++s) {',
'    long double total=0.0L;',
'    for(int j=0;j<k;++j) {',
'      double rate=bases[j]+theta*exposure[j];',
'      double lam=rgamma(shapes[j],1.0/rate);',
'      double product=lam*exposure[j];',
'      total+=(long double)product;',
'    }',
'    double theta_b=b0+(double)total;',
'    theta=rgamma(theta_a,1.0/theta_b);',
'    if(s>=burn) REAL(out)[s-burn]=theta;',
'  }',
'  PutRNGstate(); UNPROTECT(1); return out;',
'}'
  ), file.path(.survival_build_dir,"survival_gibbs.c"))
  .survival_compile <- function() {
    old <- setwd(.survival_build_dir)
    on.exit(setwd(old))
    if (.Platform$OS.type == "windows") {
      command <- file.path(R.home("bin"),"Rcmd.exe")
      args <- c("SHLIB","survival_gibbs.c")
    } else {
      command <- file.path(R.home("bin"),"R")
      args <- c("CMD","SHLIB","survival_gibbs.c")
    }
    system2(command,args,stdout=TRUE,stderr=TRUE)
  }
  .survival_build_log <- tryCatch({
    if (.Platform$OS.type == "windows" && requireNamespace("pkgbuild",quietly=TRUE))
      pkgbuild::with_build_tools(.survival_compile())
    else .survival_compile()
  }, error=function(e) conditionMessage(e))
  .survival_dll_file <- file.path(.survival_build_dir,paste0("survival_gibbs",.Platform$dynlib.ext))
  if (!file.exists(.survival_dll_file)) {
    cat(.survival_build_log,sep="\n")
    stop("C compilation failed. See the log above; set use_native <- FALSE for the slow R fallback.")
  }
  .survival_dll <- dyn.load(.survival_dll_file)
  .survival_gibbs_native <- getNativeSymbolInfo("survival_gibbs",.survival_dll)$address
  cat("Using compiled survival Gibbs loop with R random-number generators.\n")
} else cat("Using slower R Gibbs loops.\n")
cat(if(quick) "QUICK CHECK" else "FULL RUN",
    "- calibration trials:",ntrial_calibration,
    "null validation trials:",ntrial_null,"other scenario trials:",ntrial_power,"\n")
if (quick) cat("Quick-mode cutoffs and rates are noisy; use quick <- FALSE for results.\n")

t.part <- c(0, 16, 28)
n.part <- length(t.part)
nh <- 50
nc <- 25
nt <- 50
lam_c <- c(0.01, 0.03, 0.02)
var <- 100
a0 <- b0 <- 1/var

# Historical multipliers are the printed values in Supplement Table 1.
# Retain exp(0.5) from the supplied R script (rounded to 1.65 in the table).
# The source only supplied scenarios 1-2. For the added scenarios, generate
# one fixed historical dataset using seed 114 and the scenario's hazards.
# This is an explicit extension, not recovery of the authors' historical data.
scenarios <- data.frame(
  scenario=1:8,
  phi_h=c(1,1,0.90,1.11,0.37,0.30,3.00,4.06),
  phi_t=c(1,exp(0.5),exp(0.5),exp(0.5),1,1,exp(0.5),exp(0.5))
)

results <- data.frame()
for (scenario in scenarios$scenario) {
  phi_h <- scenarios$phi_h[scenario]
  phi_t <- scenarios$phi_t[scenario]
  cat("\n----------------------------------------\n")
  cat("Scenario",scenario,": historical multiplier =",phi_h,
      ", treatment multiplier =",phi_t,"\n")

  # Scenario 2 shares the same fixed history and borrowing parameters as 1.
  if (scenario != 2L) {
    lam_h <- phi_h*lam_c
    set.seed(114)
    yh <- rpexp(nh, lam_h, t.part)
    lam_est <- get_lam(yh, t.part, n.part)
    alpha <- lam_est^2/var
    beta <- lam_est/var
    cat("Calibrating borrowing functions (50000 replicates per setting)...\n")
    param <- decide_para(yh, lam_est, hr=exp(1), nc, t.part,
                         q1=0.99, q2=0.05, c=1, large=0.99, small=0.01)
    a <- param$a
    b <- param$b
    t <- T_distr(yh, lam_est, nc, t.part)
    T1 <- quantile(t, 0.995)
  }

  # Calibrate efficacy cutoffs ONCE, using baseline null trials.
  # Calibration seeds 1000001,...; evaluation seeds 101,... are disjoint.
  if (scenario == 1L) {
    cat("Calibrating EP1 efficacy cutoff under the baseline null...\n")
    calibration_EP1 <- survival_logistic_elastic(
      cutoff=1, nc, nt, lam_c, lam_c, yh, t.part, n.part,
      alpha, beta, a0, b0, a, b, c=1, ntrial=ntrial_calibration,
      seed_offset=1000000L, verbose=FALSE)
    cutoff_EP1 <- find_cutoff(calibration_EP1$posterior_prob)
    cat("Calibrating EP2 efficacy cutoff under the baseline null...\n")
    calibration_EP2 <- survival_step_elastic(
      cutoff=1, T1, nc, nt, yh, lam_c, lam_c, t.part, n.part,
      a0, b0, alpha, beta, ntrial=ntrial_calibration,
      seed_offset=1000000L, verbose=FALSE)
    cutoff_EP2 <- find_cutoff(calibration_EP2$posterior_prob)
    calibration_summary <- data.frame(
      method=c("EP1","EP2"), cutoff=c(cutoff_EP1,cutoff_EP2),
      calibration_rejection=c(mean(calibration_EP1$posterior_prob>cutoff_EP1),
                              mean(calibration_EP2$posterior_prob>cutoff_EP2)))
    print(calibration_summary, row.names=FALSE)
    cat("These cutoffs are held fixed for all eight scenarios.\n")
  }

  lam_t <- phi_t*lam_c
  ntrial <- if (scenario == 1L) ntrial_null else ntrial_power
  cat("Number of evaluation trials:",ntrial,"\n")
  cat("EP1\n")
  EP1 <- survival_logistic_elastic(
    cutoff_EP1, nc, nt, lam_c, lam_t, yh, t.part, n.part,
    alpha, beta, a0, b0, a, b, c=1, ntrial=ntrial)
  cat("EP2\n")
  EP2 <- survival_step_elastic(
    cutoff_EP2, T1, nc, nt, yh, lam_c, lam_t, t.part, n.part,
    a0, b0, alpha, beta, ntrial=ntrial)
  results <- rbind(results, data.frame(
    scenario=scenario, phi_h=phi_h, phi_t=phi_t, ntrial=ntrial,
    EP1_percent=100*EP1$prob.rej, EP1_PESS=EP1$EHSS,
    EP2_percent=100*EP2$prob.rej, EP2_PESS=EP2$EHSS))
}
cat("\nAll eight scenarios (efficacy percentages):\n")
print(results, row.names=FALSE, digits=5)
