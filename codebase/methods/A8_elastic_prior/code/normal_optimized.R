#--------------------------------------------------------------------------------#
# This file includes R code for implementing the Elastic Prior                   #
# in two arms superiority trial with normal endpoints based on one analysis.     #
# Five functions are included:                                                   #
# 1) T_distr() for generating the distribution of congruence measure T in the    #
#    homogeneous case                                                            #
# 2) decide_para() for determining tuning parameter a and b in logistic elastic  #
#    function                                                                    #
# 3) sample_poster() for sampling posterior of mean value for control arm        #
# 4) normal_logistic_elastic() for generating operating characteristics of EP1,  #
#    including probability of claiming efficacy, prior effective sample size     #
# 5) normal_step_elastic() for generating operating characteristics of EP2,      #
#    including probability of claiming efficacy, prior effective sample size     #
#--------------------------------------------------------------------------------#

library(LaplacesDemon)

### return distribution of congruence measure T in the homogeneous case ###
# Inputs:
# n0: sample size for historical data
# x0: historical data
# nc: sample size for control arm
# R: number of simulations
T_distr <- function(n0, x0, nc, R=50000){
  set.seed(1)
  u0 <- mean(x0)
  sig0 <- sd(x0)
  t <- numeric(R)
  for (i in 1:R) {
    xc <- rnorm(nc, u0, sig0)
    sp <- ((n0-1)*var(x0) + (nc-1)*var(xc))/(n0 + nc - 2) # pooled variance
    t[i] <- max(n0, nc)^(-1/4)*abs(u0-mean(xc))/(sqrt(sp/n0 + sp/nc))
  }
  return(t)
}

#-----Function to decide tuning parameter a and b in logistic elastic function------------#
# Inputs:
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# x0: historical data
# n0: sample size for historical data
# nc: sample size for control arm
# gamma: clinically highly meaningful difference
# q1: q1th percentile of congruence measure T in the homogeneous case
# q2: q2th percentile of congruence measure T in the heterogeneous case
# small: value of elastic function in the heterogeneous case
# large: value of elastic function in the homogeneous case
# R: the number of simulations
# 
# Outputs:
# a: tuning parameter in elastic function 
# b: tuning parameter in elastic function
decide_para <- function(c, x0, n0, nc, gamma, q1, q2, small, large, R){
  set.seed(1)
  u0 <- mean(x0)
  sig0 <- sd(x0)
  mc <- c(u0, u0 + gamma,  u0 - gamma)
  t <- matrix(NA, R, length(mc))
  for (i in 1:R) {
    for (j in seq_along(mc)) {
      xc <- rnorm(nc, mc[j], sig0)
      sp <- ((n0-1)*sig0^2 + (nc-1)*var(xc))/(n0 + nc - 2) # pooled variance
      t[i,j] <- max(n0, nc)^(-1/4)*abs(u0-mean(xc))/(sqrt(sp/n0 + sp/nc))
    }
  }
  quant1 <- quantile(t[,1], q1)
  quant2 <- quantile(t[,2], q2)
  quant3 <- quantile(t[,3], q2)
  KS_homo <- quant1
  KS_hete <- min(quant2, quant3)
  b <- log((1-large)*small/((1-small)*large))/((log(KS_homo))^c-(log(KS_hete))^c)
  a <- log((1-large)/large)-b*(log(KS_homo))^c
  return(list(a=a, b=b))
}

#-----Function to sample posterior of mean value for control arm------------#
# Inputs:
# x0: historical data
# n0: sample size for historical data
# xc: control data
# nc: sample size for control arm
# gt: value of elastic function at current congruence measure t between historical and control data
# sim: number of simulated trial
# nburn: number of simulated trial in burn-in process
# 
# Outputs:
# muc_post: posterior of mean value for control arm
sample_poster <- function(x0, n0, xc, nc, gt, sim=20000, nburn=10000){
  # These quantities are fixed throughout this trial's Gibbs chain.
  mean_c <- mean(xc)
  var_c <- var(xc)
  mean_h <- mean(x0)
  D <- var(x0)/(n0*gt)
  alpha <- (1 + nc)/2
  if (!is.null(.normal_gibbs_native)) {
    muc_post <- .Call(.normal_gibbs_native, as.double(mean_c), as.double(var_c),
                     as.double(mean_h), as.double(D), as.double(nc),
                     as.integer(sim), as.integer(nburn))
    return(list(muc_post=muc_post))
  }
  # Portable fallback: the same updates, with repeated summaries cached.
  muc_post <- numeric(sim-nburn)
  muc <- mean_c
  for (s in 1:sim) {
    beta <- nc*(var_c + (mean_c - muc)^2)/2
    sig <- 1 / rgamma(1, shape=alpha, rate=beta)
    mu <- (nc*mean_c*D + sig*mean_h)/(nc*D + sig)
    var <- sig*D/(D*nc + sig)
    muc <- rnorm(1, mu, sqrt(var))
    if (s > nburn) muc_post[s-nburn] <- muc
  }
  return(list(muc_post=muc_post))
}

#-----Function to obtain the operating characteristics of EP1-------------------#
# Inputs:
# a: calibrated parameter obtained from decide_para()
# b: calibrated parameter obtained from decide_para()
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# n0: sample size for historical data
# x0: historical data
# nc: sample size for control arm
# uc: true mean value for control arm
# sigc: true standard deviation for control arm
# nt: sample size for treatment arm
# ut: true mean value for treatment arm
# sigt: true standard deviation for treatment arm
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# ntrial: number of simulated trial
# 
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
normal_logistic_elastic <- function(a, b, c, n0, x0, nc, uc, sigc, nt, ut, sigt, cutoff, ntrial){
  rej_null <- 0
  ess <- numeric(ntrial)
  for(trial in 1:ntrial){
    set.seed(100 + trial)
    # generate control and treatment data
    xc <- rnorm(nc, uc, sigc)
    xt <- rnorm(nt, ut, sigt)
    # calculate statistic and g(t)
    sp <- ((n0-1)*var(x0) + (nc-1)*var(xc))/(n0 + nc - 2) # pooled variance
    T <- max(n0, nc)^(-1/4)*abs(mean(x0)-mean(xc))/(sqrt(sp/n0 + sp/nc))
    gt <- 1/(1 + exp(a + b*(log(T))^c))
    if(gt == 0) gt <- 0.00001
    # record prior effective sample size
    ess[trial] <- gt*n0
    # posterior for control arm
    temp <- sample_poster(x0, n0, xc, nc, gt)
    muc <- temp$muc_post
    # posterior for treatment arm
    t.par1 <- mean(xt)
    t.par2 <- var(xt)/nt
    mut <- rst(10000, t.par1, sqrt(t.par2), nt - 1)
    # probability that treatment is superior to control
    pp <- mean(mut > muc)
    if(pp > cutoff){
      rej_null <- rej_null + 1
    }
  }
  EHSS <- mean(ess)
  prob.rej <- rej_null/ntrial
  cat("probability of claiming efficacy is", prob.rej, "\n")
  cat("effective historical sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  invisible(list(prob.rej=prob.rej, EHSS=EHSS))
}

#-----Function to obtain the operating characteristics of EP2-------------------#
# Inputs:
# T1: q1th percentile of congruence measure T in the homogeneous case
# n0: sample size for historical data
# x0: historical data
# nc: sample size for control arm
# uc: true mean value for control arm
# sigc: true standard deviation for control arm
# nt: sample size for treatment arm
# ut: true mean value for treatment arm
# sigt: true standard deviation for treatment arm
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# ntrial: number of simulated trial
#
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
normal_step_elastic <- function(T1, n0, x0, nc, uc, sigc, nt, ut, sigt, cutoff, ntrial){
  rej_null <- 0
  ess <- numeric(ntrial)
  for(trial in 1:ntrial){
    set.seed(100 + trial)
    # generate control and treatment data
    xc <- rnorm(nc, uc, sigc)
    xt <- rnorm(nt, ut, sigt)
    # calculate statistic and g(t)
    sp <- ((n0-1)*var(x0) + (nc-1)*var(xc))/(n0 + nc - 2) # pooled variance
    T <- max(n0, nc)^(-1/4)*abs(mean(x0)-mean(xc))/(sqrt(sp/n0 + sp/nc))
    if(T <= T1){
      gt <- 1
      temp <- sample_poster(x0, n0, xc, nc, gt)
      muc <- temp$muc_post
    }else{
      gt <- 0
      muc <- rst(10000, mean(xc), sqrt(var(xc)/nc), nc - 1)
    }
    # record prior effective sample size
    ess[trial] <- gt*n0
    # posterior for treatment arm
    t.par1 <- mean(xt)
    t.par2 <- var(xt)/nt
    mut <- rst(10000, t.par1, sqrt(t.par2), nt - 1)
    # probability that treatment is superior to control
    pp <- mean(mut > muc)
    if(pp > cutoff){
      rej_null <- rej_null + 1
    }
  }
  EHSS <- mean(ess)
  prob.rej <- rej_null/ntrial
  cat("probability of claiming efficacy is", prob.rej, "\n")
  cat("effective historical sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  invisible(list(prob.rej=prob.rej, EHSS=EHSS))
}

#-----Execution settings and optional native Gibbs loop-----------------------#
# Full reproduction counts by default. Quick mode changes only trial counts.
quick <- FALSE
ntrial_null <- if (quick) 100L else 10000L
ntrial_power <- if (quick) 100L else 1000L

# A C compiler enables the largest speedup (Rtools on Windows).
# No Rcpp package is needed. If compilation fails, use the cached R loop above.
# C calls R's own gamma/normal generators in the original order.
.normal_gibbs_native <- NULL
.normal_build_dir <- tempfile("normal_gibbs_")
dir.create(.normal_build_dir)
.normal_c_file <- file.path(.normal_build_dir, "normal_gibbs.c")
.normal_dll_file <- file.path(.normal_build_dir, paste0("normal_gibbs", .Platform$dynlib.ext))
writeLines(c(
'#include <R.h>',
'#include <Rinternals.h>',
'#include <Rmath.h>',
'#include <R_ext/Random.h>',
'SEXP normal_gibbs(SEXP mc_, SEXP vc_, SEXP mh_, SEXP D_, SEXP nc_, SEXP sim_, SEXP burn_) {',
'  double mc=asReal(mc_), vc=asReal(vc_), mh=asReal(mh_), D=asReal(D_), nc=asReal(nc_);',
'  int sim=asInteger(sim_), burn=asInteger(burn_);',
'  if (burn < 0 || sim < burn) error("Require 0 <= nburn <= sim");',
'  SEXP out=PROTECT(allocVector(REALSXP,sim-burn));',
'  double muc=mc, alpha=(1.0+nc)/2.0;',
'  GetRNGstate();',
'  for (int s=0; s<sim; ++s) {',
'    double delta=mc-muc;',
'    double beta=nc*(vc+delta*delta)/2.0;',
'    double sig=1.0/rgamma(alpha,1.0/beta);',
'    double mu=(nc*mc*D+sig*mh)/(nc*D+sig);',
'    double variance=sig*D/(D*nc+sig);',
'    muc=rnorm(mu,sqrt(variance));',
'    if(s>=burn) REAL(out)[s-burn]=muc;',
'  }',
'  PutRNGstate();',
'  UNPROTECT(1);',
'  return out;',
'}'
), .normal_c_file)
.normal_compile <- function() {
  # R's make rules do not safely preserve absolute Windows source paths.
  # Build with relative filenames, including when the temp path has spaces.
  old <- setwd(.normal_build_dir)
  on.exit(setwd(old))
  if (.Platform$OS.type == "windows") {
    command <- file.path(R.home("bin"), "Rcmd.exe")
    args <- c("SHLIB", "normal_gibbs.c")
  } else {
    command <- file.path(R.home("bin"), "R")
    args <- c("CMD", "SHLIB", "normal_gibbs.c")
  }
  system2(command, args, stdout=TRUE, stderr=TRUE)
}
.normal_build_log <- tryCatch(
  suppressWarnings(.normal_compile()),
  error=function(e) conditionMessage(e))
if (file.exists(.normal_dll_file)) {
  .normal_dll <- dyn.load(.normal_dll_file)
  .normal_gibbs_native <- getNativeSymbolInfo("normal_gibbs", .normal_dll)$address
  cat("Using compiled Gibbs loop with R random-number generators.\n")
} else {
  cat(.normal_build_log, sep="\n")
  cat("C compilation unavailable: using the cached R Gibbs loop.\n",
      "For native acceleration on Windows, install Rtools matching your R version.\n")
}
sample_poster <- compiler::cmpfun(sample_poster)
cat(if (quick) "QUICK CHECK" else "FULL RUN", "- null trials:", ntrial_null,
    "power trials:", ntrial_power, "\n")

## historical data
set.seed(8172)
n0 <- 50
u0 <- 1
sig0 <- 1
x0_baseline <- rnorm(n0, u0, sig0)

## control and treatment
nc <- 25
nt <- 50
sigc <- 1
sigt <- 1
cutoff <- 0.918

# All eight scenarios from Table 1, using the earlier eight-scenario extension.
# Shift the same historical residuals; retain the original formulas and cutoff.
scenarios <- data.frame(scenario=1:8,
  historical_mean=c(1,1,.9,1.1,0,-.5,2,2.5),
  control_mean=rep(1,8),
  treatment_mean=c(1,1.5,1.5,1.5,1,1,1.5,1.5))
results <- data.frame()
for (scenario in scenarios$scenario) {
  u0 <- scenarios$historical_mean[scenario]
  uc <- scenarios$control_mean[scenario]
  ut <- scenarios$treatment_mean[scenario]
  x0 <- x0_baseline + (u0-1)
  ntrial <- if (scenario == 1L) ntrial_null else ntrial_power
  cat("\n----------------------------------------\n")
  cat("Scenario", scenario, ": historical mean =", u0,
      ", control mean =", uc, ", treatment mean =", ut, "\n")
  cat("Number of trials:", ntrial, "\n")

  ################# EP1 with smooth elastic function #######################
  ## obtain calibrated a and b in smooth elastic function
  para <- decide_para(c=1, x0, n0, nc, gamma=1, q1=0.95, q2=0.02,
                      small=0.01, large=0.99, R=50000)
  a <- para$a
  b <- para$b
  cat("\nEP1\n")
  EP1 <- normal_logistic_elastic(a, b, c=1, n0, x0, nc, uc, sigc,
    nt, ut, sigt, cutoff=cutoff, ntrial=ntrial)

  ################# EP2 with step elastic function #######################
  ## obtain q1th percentile of congruence measure T
  t <- T_distr(n0, x0, nc, R=50000)
  T1 <- quantile(t, 0.987)
  cat("\nEP2\n")
  EP2 <- normal_step_elastic(T1, n0, x0, nc, uc, sigc,
    nt, ut, sigt, cutoff=cutoff, ntrial=ntrial)
  results <- rbind(results, data.frame(scenario=scenario,
    historical_mean=u0, control_mean=uc, treatment_mean=ut, ntrial=ntrial,
    EP1_percent=100*EP1$prob.rej, EP1_PESS=EP1$EHSS,
    EP2_percent=100*EP2$prob.rej, EP2_PESS=EP2$EHSS))
}

cat("\nAll eight scenarios: percentage of claiming efficacy and PESS\n")
cat("Fixed efficacy cutoff for EP1 and EP2:", cutoff, "\n")
# Keep unrounded numeric values in results; round only the printed table.
summary_table <- results[, c("scenario", "ntrial", "EP1_percent", "EP1_PESS",
                              "EP2_percent", "EP2_PESS")]
summary_table[, c("EP1_percent", "EP1_PESS", "EP2_percent", "EP2_PESS")] <-
  round(summary_table[, c("EP1_percent", "EP1_PESS", "EP2_percent", "EP2_PESS")], 2)
print(summary_table, row.names=FALSE)
