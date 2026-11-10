# Optimized normal-outcome example with covariates: EPC1 and EPC2.
# Original posterior formulas and five public functions are retained.
# Accelerations: cache fixed summaries; compute Fisher's combination directly;
# optionally run the Gibbs loop in C using R's own RNG in the original order.
# Calibrate separate efficacy cutoffs on 10000 baseline-null trials and evaluate
# on disjoint seeds; retain those cutoffs in all eight supplement Table 2 rows.
# Review 2026-11-10 (Steve's side): the evaluation calls passed the literal 0.912
# instead of the calibrated cutoffs. The choice is now the switch
# use_calibrated_cutoff below: TRUE (default) does what this header says,
# FALSE evaluates with the source cutoff 0.912 for comparison with the paper.
#
# Source conventions retained (not silently corrected):
# - Variance update uses nc*var(xc); see the note above sample_poster().
# - Outcome SD is 1.1; current continuous-covariate SD is sd_h2.
#   Appendix J writes N(mean,1.1) and covariate N(4,1); this script preserves
#   the supplied R settings rather than resolving the notation differently.
# - Historical binary covariate is a fixed success count, as in the source.
# - Existing borrowing quantiles and the logistic minimum weight are retained.
# Added scenarios shift the original continuous historical samples and set
# binary success counts from the table. The authors' exact added samples are
# unavailable; this extension does not establish exact table reproduction.
# Only EPC1/EPC2 are run here, as in the original covariate script.
#
# Validation (R 4.3.3): retained posterior draws and final RNG states matched
# the original at four borrowing weights, and complete trials matched in the
# logistic, step-borrowing and step-no-borrowing branches. Both calibration
# branches also matched. Reference package definitions were invgamma 1.2 and
# metap 1.14; the direct base-R replacements matched those functions in tests.
# With the original cutoff 0.912, null rejection was 5.06% for both methods;
# scenario 2 power was 90.3% for both. Published values: 5.05%/5.02% and 90.3%/90.3%.
# Full recalibrated run: cutoffs 0.918900/0.918905; calibration rejection
# 4.99%/5.00%; independent null rejection 4.48%/4.48%. Cutoffs are computed
# afresh, not hardcoded to these reference results. Calibration and validation
# both have simulation uncertainty. Added historical-sample choices and source
# conventions also limit exact published-table reproduction.
# Full eight-scenario run took approximately 345 seconds in the test environment.

#---------------------------------------------------------------------------------#
# This file includes R code for implementing the Elastic Prior                    #
# in two arms superiority trial with normal endpoints and two covariates based    #
# on one analysis.                                                                #
# Five functions are included:                                                    #
# 1) T_distr() for generating the distribution of congruence measure T in the     #
#    homogeneous case                                                             #
# 2) decide_para() for determining tuning parameter a and b in logistic elastic   #
#    function                                                                     #
# 3) sample_poster() for sampling posterior of mean value for control arm         #
# 4) normal_cov_logistic_elastic for generating operating characteristics of      #
#    EPC1, including probability of claiming efficacy, prior effective sample size#
# 5) normal_cov_step_elastic for generating operating characteristics of EPC2,    #
#    including probability of claiming efficacy, prior effective sample size      #
#---------------------------------------------------------------------------------#

library(LaplacesDemon)
# invgamma::rinvgamma(n, shape, rate) equals 1/rgamma(n, shape, rate).
# Fisher's sumlog calculation below replaces metap without changing the rule.

# Acceleration helper: same p-value filtering, warnings and Fisher calculation
# as metap::sumlog(p)$p, but return -log(p) without constructing its output list.
.cov_fisher_T <- function(p) {
  keep <- (p>0) & (p<=1)
  if (sum(keep)<2) {
    warning("Must have at least two valid p values")
    return(NA_real_)
  }
  if (sum(keep)!=length(p)) warning("Some studies omitted")
  -log(pchisq((-2)*sum(log(p[keep])), 2*sum(keep), lower.tail=FALSE))
}

### return distribution of congruence measure T in the homogeneous case ###
# Inputs:
# n0: sample size for historical data
# x0: outcome data for historical arm
# cov0_1: covariate 1 for historical arm
# cov0_2: covariate 2 for historical arm
# nc: sample size for control arm
# R: number of simulations
T_distr <- function(n0, x0, cov0_1, cov0_2, nc, R=50000){
  mean_h <- mean(x0)
  var_h <- var(x0)
  sd_h <- sd(x0)
  mean_h2 <- mean(cov0_2)
  var_h2 <- var(cov0_2)
  sd_h2 <- sd(cov0_2)
  set.seed(1)
  t <- numeric(R)
  for (i in 1:R) {
    out <- rnorm(nc, mean_h, sd_h)
    cov1 <- rbinom(1, nc, cov0_1/n0)
    cov2 <- rnorm(nc, mean_h2, sd_h2)
    s <- sqrt(((n0-1)*var_h + (nc-1)*var(out))/(n0+nc-2))
    tstat <- abs((mean_h-mean(out))/(s*sqrt(1/n0+1/nc)))
    p1 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
    phat <- (cov0_1 + cov1)/(n0 + nc)
    O <- cbind(c(cov0_1, cov1), c(n0-cov0_1, nc-cov1))
    E <- cbind(c(n0, nc) * phat, c(n0, nc) * (1 - phat))
    chi <- sum((O - E)^2/E)
    p2 <- 1-pchisq(max(n0, nc)^(-1/4)*chi, 1)
    s <- sqrt(((n0-1)*var_h2 + (nc-1)*var(cov2))/(n0+nc-2))
    tstat <- abs((mean_h2-mean(cov2))/(s*sqrt(1/n0+1/nc)))
    p3 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
    pval <- c(p1, p2, p3)
    t[i] <- .cov_fisher_T(pval)
  }
  return(t)
}

#-----Function to decide tuning parameter a and b in logistic elastic function------------#
# Inputs:
# n0: sample size for historical data
# x0: outcome data for historical arm
# cov0_1: covariate 1 for historical arm
# cov0_2: covariate 2 for historical arm
# nc: sample size for control arm
# gamma: clinically highly meaningful differences for outcome and covariates
# q1: q1th percentile of congruence measure T in the homogeneous case
# q2: q2th percentile of congruence measure T in the heterogeneous case
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# small: value of elastic function in the heterogeneous case
# large: value of elastic function in the homogeneous case
# R: the number of simulations
# 
# Outputs:
# a: tuning parameter in elastic function 
# b: tuning parameter in elastic function
decide_para <- function(n0, x0, cov0_1, cov0_2, nc, gamma, q1, q2, c=1, small, large, R=50000){
  mean_h <- mean(x0)
  var_h <- var(x0)
  sd_h <- sd(x0)
  mean_h2 <- mean(cov0_2)
  var_h2 <- var(cov0_2)
  sd_h2 <- sd(cov0_2)
  set.seed(1)
  mc <- c(mean_h, mean_h + gamma[1],  mean_h - gamma[1])
  cc2 <- c(mean_h2, mean_h2 + gamma[3],  mean_h2 - gamma[3])
  p0 <- cov0_1/n0
  if(p0 - gamma[2] < 0){
    cc1 <- c(p0, p0 + gamma[2])
    m <- rbind(c(mc[1], cc1[1], cc2[1]),
               c(mc[2], cc1[2], cc2[2]),
               c(mc[2], cc1[2], cc2[3]),
               c(mc[3], cc1[2], cc2[2]),
               c(mc[3], cc1[2], cc2[3]))
  }else if(p0 + gamma[2] > 1){
    cc1 <- c(p0, p0 - gamma[2])
    m <- rbind(c(mc[1], cc1[1], cc2[1]),
               c(mc[2], cc1[2], cc2[2]),
               c(mc[2], cc1[2], cc2[3]),
               c(mc[3], cc1[2], cc2[2]),
               c(mc[3], cc1[2], cc2[3]))
  }else{
    cc1 <- c(p0, p0 + gamma[2], p0 - gamma[2])
    m <- rbind(c(mc[1], cc1[1], cc2[1]),
               c(mc[2], cc1[2], cc2[2]),
               c(mc[2], cc1[2], cc2[3]),
               c(mc[2], cc1[3], cc2[2]),
               c(mc[3], cc1[2], cc2[2]),
               c(mc[2], cc1[3], cc2[3]),
               c(mc[3], cc1[2], cc2[3]),
               c(mc[3], cc1[3], cc2[2]),
               c(mc[3], cc1[3], cc2[3]))
  }
  t <- matrix(NA, R, dim(m)[1])
  for (i in 1:R) {
    for (j in 1:dim(m)[1]) {
      out <- rnorm(nc, m[j, 1], sd_h)
      cov1 <- rbinom(1, nc, m[j, 2])
      cov2 <- rnorm(nc, m[j, 3], sd_h2)
      s <- sqrt(((n0-1)*var_h + (nc-1)*var(out))/(n0+nc-2))
      tstat <- abs((mean_h-mean(out))/(s*sqrt(1/n0+1/nc)))
      p1 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
      phat <- (cov0_1 + cov1)/(n0 + nc)
      O <- cbind(c(cov0_1, cov1), c(n0-cov0_1, nc-cov1))
      E <- cbind(c(n0, nc) * phat, c(n0, nc) * (1 - phat))
      chi <- sum((O - E)^2/E)
      p2 <- 1-pchisq(max(n0, nc)^(-1/4)*chi, 1)
      s <- sqrt(((n0-1)*var_h2 + (nc-1)*var(cov2))/(n0+nc-2))
      tstat <- abs((mean_h2-mean(cov2))/(s*sqrt(1/n0+1/nc)))
      p3 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
      pval <- c(p1, p2, p3)
      t[i,j] <- .cov_fisher_T(pval)
    }
  }
  quant1 <- quantile(t[,1], q1)
  quant2 <- sapply(2:dim(t)[2], function(x) quantile(t[ ,x], q2))
  KS_homo <- quant1
  KS_hete <- min(quant2)
  b <- log((1-large)*small/((1-small)*large))/((log(KS_homo))^c-(log(KS_hete))^c)
  a <- log((1-large)/large)-b*(log(KS_homo))^c
  return(list(a=a, b=b))
}


#-----Function to sample posterior of mean value for control arm------------#
# Source-formula caveat (not changed in this reproduction):
# beta uses nc*var(xc), although R var() divides by nc-1. The normal-likelihood
# identity is sum((xc-muc)^2)=(nc-1)*var(xc)+nc*(mean(xc)-muc)^2.
# Thus the source scale exceeds half that sum by var(xc)/2. The paper does not
# explicitly state this Gibbs full conditional or its full nuisance prior.
# We preserve both the source scale and shape (nc+1)/2; acceleration tests
# establish source equivalence, not a proof of the intended posterior model.
# This caveat is separate from cutoff calibration and from C acceleration.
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
  mean_c <- mean(xc)
  var_c <- var(xc)
  mean_h <- mean(x0)
  D <- var(x0)/(n0*gt)
  alpha <- (1+nc)/2
  if (!is.null(.cov_gibbs_native)) {
    return(.Call(.cov_gibbs_native,as.double(mean_c),as.double(var_c),
                 as.double(mean_h),as.double(D),as.double(nc),
                 as.integer(sim),as.integer(nburn)))
  }
  muc_post <- numeric(sim-nburn)
  muc_ini <- mean_c
  muc <- muc_ini
  for (s in 1:sim) {
    # sample control variance from posterior
    beta <- nc*(var_c + (mean_c - muc)^2)/2
    sig <- 1/rgamma(1, shape=alpha, rate=beta)
    # sample mean from posterior
    mu <- (nc*mean_c*D + sig*mean_h)/(nc*D + sig)
    var <- sig*D/(D*nc + sig)
    muc <- rnorm(1, mu, sqrt(var)) 
    if(s > nburn){
      muc_post[s-nburn] <- muc
    }
  }
  return(muc_post=muc_post)
}


#-----Function to obtain the operating characteristics of EPC1-------------------#
# Inputs:
# n0: sample size for historical data
# x0: outcome data for historical arm
# cov0_1: covariate 1 for historical arm
# cov0_2: covariate 2 for historical arm
# nc: sample size for control arm
# uc: true mean value of outcome for control arm
# sigc: true standard deviation of outcome for control arm
# pc_1: true rate of covariate 1 for control arm
# cu: true mean value of covariate 2 for control arm
# csig: true standard deviarion of covariate 2 for control arm
# nt: sample size for treatment arm
# ut: true mean value of outcome for treatment arm
# sigt: true standard deviation of outcome for treatment arm
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# a: calibrated parameter obtained from decide_para()
# b: calibrated parameter obtained from decide_para()
# c: pre-specified tuning parameter controlling the shape of elastic function. Here, we fix it by 1
# seed_offset: seed for trial j is seed_offset+j
# verbose: print operating characteristics
# ntrial: number of simulated trial
# 
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
normal_cov_logistic_elastic <- function(n0, x0, cov0_1, cov0_2, nc, uc, sigc, pc_1, cu, csig, nt, ut, sigt, cutoff, a, b, c=1, ntrial, seed_offset=100L, verbose=TRUE){
  mean_h <- mean(x0)
  var_h <- var(x0)
  sd_h <- sd(x0)
  mean_h2 <- mean(cov0_2)
  var_h2 <- var(cov0_2)
  sd_h2 <- sd(cov0_2)
  rej_null <- 0
  ess <- numeric(ntrial)
  posterior_prob <- numeric(ntrial)
  for(trial in 1:ntrial){
    set.seed(seed_offset + trial)
    # generate control and treatment data
    xc <- rnorm(nc, uc, sigc)
    xt <- rnorm(nt, ut, sigt)
    cov1 <- rbinom(1, nc, pc_1)
    cov2 <- rnorm(nc, cu, csig)
    # calculate statistic and g(t)
    # obtain p value for outcome
    s <- sqrt(((n0-1)*var_h + (nc-1)*var(xc))/(n0+nc-2))
    tstat <- abs((mean_h-mean(xc))/(s*sqrt(1/n0+1/nc)))
    p1 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
    # obtain p value for covariate 1
    phat <- (cov0_1 + cov1)/(n0 + nc)
    O <- cbind(c(cov0_1, cov1), c(n0-cov0_1, nc-cov1))
    E <- cbind(c(n0, nc) * phat, c(n0, nc) * (1 - phat))
    chi <- sum((O - E)^2/E)
    p2 <- 1-pchisq(max(n0, nc)^(-1/4)*chi, 1)
    # obtain p value for covariate 2
    s <- sqrt(((n0-1)*var_h2 + (nc-1)*var(cov2))/(n0+nc-2))
    tstat <- abs((mean_h2-mean(cov2))/(s*sqrt(1/n0+1/nc)))
    p3 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
    pval <- c(p1, p2, p3)
    T <- .cov_fisher_T(pval)
    gt <- 1/(1 + exp(a + b*(log(T))^c))
    if(gt == 0) gt <- 0.00001
    # record effective historical sample size
    ess[trial] <- gt*n0
    # posterior for control arm
    muc <- sample_poster(x0, n0, xc, nc, gt)
    # posterior for treatment arm
    t.par1 <- mean(xt)
    t.par2 <- var(xt)/nt
    mut <- rst(10000, t.par1, sqrt(t.par2), nt - 1)
    # probability that treatment is superior to control
    pp <- mean(mut > muc)
    posterior_prob[trial] <- pp
    if(pp > cutoff){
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


#-----Function to obtain the operating characteristics of EPC2-------------------#
# Inputs:
# T1: q1th percentile of congruence measure T in the homogeneous case
# n0: sample size for historical data
# x0: outcome data for historical arm
# cov0_1: covariate 1 for historical arm
# cov0_2: covariate 2 for historical arm
# nc: sample size for control arm
# uc: true mean value of outcome for control arm
# sigc: true standard deviation of outcome for control arm
# pc_1: true rate of covariate 1 for control arm
# cu: true mean value of covariate 2 for control arm
# csig: true standard deviarion of covariate 2 for control arm
# nt: sample size for treatment arm
# ut: true mean value of outcome for treatment arm
# sigt: true standard deviation of outcome for treatment arm
# cutoff: the efficacy evaluation probability cutoff, calibrated through simulations
# seed_offset: seed for trial j is seed_offset+j
# verbose: print operating characteristics
# ntrial: number of simulated trial
#
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
normal_cov_step_elastic <- function(T1, n0, x0, cov0_1, cov0_2, nc, uc, sigc, pc_1, cu, csig, nt, ut, sigt, cutoff, ntrial, seed_offset=100L, verbose=TRUE){
  mean_h <- mean(x0)
  var_h <- var(x0)
  sd_h <- sd(x0)
  mean_h2 <- mean(cov0_2)
  var_h2 <- var(cov0_2)
  sd_h2 <- sd(cov0_2)
  rej_null <- 0
  ess <- numeric(ntrial)
  posterior_prob <- numeric(ntrial)
  for(trial in 1:ntrial){
    set.seed(seed_offset + trial)
    # generate control and treatment data
    xc <- rnorm(nc, uc, sigc)
    xt <- rnorm(nt, ut, sigt)
    cov1 <- rbinom(1, nc, pc_1)
    cov2 <- rnorm(nc, cu, csig)
    # calculate statistic and g(t)
    # obtain p value for outcome
    s <- sqrt(((n0-1)*var_h + (nc-1)*var(xc))/(n0+nc-2))
    tstat <- abs((mean_h-mean(xc))/(s*sqrt(1/n0+1/nc)))
    p1 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
    # obtain p value for covariate 1
    phat <- (cov0_1 + cov1)/(n0 + nc)
    O <- cbind(c(cov0_1, cov1), c(n0-cov0_1, nc-cov1))
    E <- cbind(c(n0, nc) * phat, c(n0, nc) * (1 - phat))
    chi <- sum((O - E)^2/E)
    p2 <- 1-pchisq(max(n0, nc)^(-1/4)*chi, 1)
    # obtain p value for covariate 2
    s <- sqrt(((n0-1)*var_h2 + (nc-1)*var(cov2))/(n0+nc-2))
    tstat <- abs((mean_h2-mean(cov2))/(s*sqrt(1/n0+1/nc)))
    p3 <-2*(1-pt(max(n0, nc)^(-1/4)*tstat, nc+n0-2))
    pval <- c(p1, p2, p3)
    T <- .cov_fisher_T(pval)
    if(T <= T1){
      gt <- 1
      muc <- sample_poster(x0, n0, xc, nc, gt)
    }else{
      gt <- 0
      muc <- rst(10000, mean(xc), sqrt(var(xc)/nc), nc - 1)
    }
    # record effective historical sample size
    ess[trial] <- gt*n0
    # posterior for treatment arm
    t.par1 <- mean(xt)
    t.par2 <- var(xt)/nt
    mut <- rst(10000, t.par1, sqrt(t.par2), nt - 1)
    # probability that treatment is superior to control
    pp <- mean(mut > muc)
    posterior_prob[trial] <- pp
    if(pp > cutoff){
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

#-----Run settings------------------------------------------------------------#
quick <- FALSE
use_native <- TRUE
# TRUE: evaluate with the cutoffs calibrated below. FALSE: the source cutoff 0.912.
# A8_USE_CALIBRATED_CUTOFF=0 in the environment selects FALSE without editing the file.
use_calibrated_cutoff <- !identical(Sys.getenv("A8_USE_CALIBRATED_CUTOFF"), "0")
source_cutoff <- 0.912
ntrial_calibration <- if (quick) 100L else 10000L
ntrial_null <- if (quick) 100L else 10000L
ntrial_other <- if (quick) 100L else 1000L

# Compile once. On Windows this requires Rtools matching the R installation.
.cov_gibbs_native <- NULL
if (use_native) {
  .cov_build_dir <- tempfile('cov_gibbs_')
  dir.create(.cov_build_dir)
  writeLines(c(
'#include <R.h>',
'#include <Rinternals.h>',
'#include <Rmath.h>',
'#include <R_ext/Random.h>',
'SEXP cov_gibbs(SEXP mc_, SEXP vc_, SEXP mh_, SEXP D_, SEXP nc_, SEXP sim_, SEXP burn_) {',
'  double mc=asReal(mc_), vc=asReal(vc_), mh=asReal(mh_), D=asReal(D_);',
'  double nc=asReal(nc_), alpha=(1.0+nc)/2.0, muc=mc;',
'  int sim=asInteger(sim_), burn=asInteger(burn_);',
'  if(sim<burn || burn<0 || D<=0 || nc<=0) error("Invalid Gibbs inputs");',
'  SEXP out=PROTECT(allocVector(REALSXP,sim-burn));',
'  GetRNGstate();',
'  for(int s=0;s<sim;++s) {',
'    double delta=mc-muc;',
'    double beta=nc*(vc+delta*delta)/2.0;',
'    double gam=rgamma(alpha,1.0/beta);',
'    double sig=1.0/gam;',
'    double mu=(nc*mc*D+sig*mh)/(nc*D+sig);',
'    double var=sig*D/(D*nc+sig);',
'    muc=rnorm(mu,sqrt(var));',
'    if(s>=burn) REAL(out)[s-burn]=muc;',
'  }',
'  PutRNGstate(); UNPROTECT(1); return out;',
'}'
  ),file.path(.cov_build_dir,'cov_gibbs.c'))
  .cov_compile <- function() {
    old <- setwd(.cov_build_dir)
    on.exit(setwd(old))
    if (.Platform$OS.type == 'windows') {
      command <- file.path(R.home('bin'),'Rcmd.exe')
      args <- c('SHLIB','cov_gibbs.c')
    } else {
      command <- file.path(R.home('bin'),'R')
      args <- c('CMD','SHLIB','cov_gibbs.c')
    }
    system2(command,args,stdout=TRUE,stderr=TRUE)
  }
  .cov_build_log <- tryCatch({
    if (.Platform$OS.type == 'windows' && requireNamespace('pkgbuild',quietly=TRUE))
      pkgbuild::with_build_tools(.cov_compile()) else .cov_compile()
  },error=function(e) conditionMessage(e))
  .cov_dll_file <- file.path(.cov_build_dir,paste0('cov_gibbs',.Platform$dynlib.ext))
  if (!file.exists(.cov_dll_file)) {
    cat(.cov_build_log,sep='\n')
    stop('C compilation failed; see the log above. Set use_native <- FALSE for the slower R fallback.')
  }
  .cov_dll <- dyn.load(.cov_dll_file)
  .cov_gibbs_native <- getNativeSymbolInfo('cov_gibbs',.cov_dll)$address
  cat('Using compiled covariate Gibbs loop with R random-number generators.\n')
} else cat('Using slower R Gibbs loop.\n')

find_cutoff <- function(posterior_prob, target=0.05) {
  stopifnot(length(posterior_prob)>0, all(is.finite(posterior_prob)),
            all(posterior_prob>=0 & posterior_prob<=1), target>0, target<1)
  unname(quantile(posterior_prob,1-target,type=7))
}
## Historical data: retain source seeds and standard deviations.
set.seed(8172)
n0 <- 50
u0 <- 1
sig0 <- 1.1
x0_baseline <- rnorm(n0,u0,sig0)
set.seed(4310)
cov0_2_baseline <- rnorm(n0,4,1)

## Control and treatment settings from the original script.
nc <- 25
nt <- 50
sigc <- 1.1
sigt <- 1.1
csig <- sd(cov0_2_baseline)
pc_1 <- 0.4
cu <- 4
uc <- 1

# Supplement Table 2 (the source code calls this Table 5).
# The supplied script only ran scenarios 1-2. Retain their historical samples,
# shift their continuous values, and set the historical binary success count.
scenarios <- data.frame(scenario=1:8,
  historical_mean=c(1,1,.9,1.1,0,-.5,2,2.5),
  treatment_mean=c(1,1.5,1.5,1.5,1,1,1.5,1.5),
  historical_binary=c(.4,.4,.38,.42,.2,.14,.6,.7),
  historical_continuous=c(4,4,3.9,4.1,2.5,2,5.5,6))
cat(if(quick) 'QUICK CHECK' else 'FULL RUN',
    '- calibration:',ntrial_calibration,'null validation:',ntrial_null,
    'other scenarios:',ntrial_other,'\n')
if(quick) cat('Quick mode is only an execution check; its cutoffs and rates are noisy.\n')
results <- data.frame()
for (scenario in scenarios$scenario) {
  u0 <- scenarios$historical_mean[scenario]
  ut <- scenarios$treatment_mean[scenario]
  x0 <- x0_baseline+(u0-1)
  cov0_1 <- round(n0*scenarios$historical_binary[scenario])
  cov0_2 <- cov0_2_baseline+(scenarios$historical_continuous[scenario]-4)
  cat('\n----------------------------------------\n')
  cat('Scenario',scenario,': historical outcome mean =',u0,
      ', historical covariates =',cov0_1/n0,scenarios$historical_continuous[scenario],
      ', treatment mean =',ut,'\n')
  if(scenario != 2L) {
    cat('Calibrating borrowing functions (50000 replicates per setting)...\n')
    para <- decide_para(n0,x0,cov0_1,cov0_2,nc,gamma=c(1,.2,1.5),
      q1=.999,q2=.001,c=1,small=.01,large=.99)
    a <- para$a
    b <- para$b
    t <- T_distr(n0,x0,cov0_1,cov0_2,nc)
    T1 <- quantile(t,.999)
    stopifnot(is.finite(a),is.finite(b),is.finite(T1))
  }
  if(scenario == 1L) {
    cat('Calibrating EPC1 efficacy cutoff under baseline null...\n')
    calibration_EPC1 <- normal_cov_logistic_elastic(n0,x0,cov0_1,cov0_2,
      nc,uc,sigc,pc_1,cu,csig,nt,ut=1,sigt,cutoff=1,a,b,c=1,
      ntrial=ntrial_calibration,seed_offset=1000000L,verbose=FALSE)
    cutoff_EPC1 <- find_cutoff(calibration_EPC1$posterior_prob)
    cat('Calibrating EPC2 efficacy cutoff under baseline null...\n')
    calibration_EPC2 <- normal_cov_step_elastic(T1,n0,x0,cov0_1,cov0_2,
      nc,uc,sigc,pc_1,cu,csig,nt,ut=1,sigt,cutoff=1,
      ntrial=ntrial_calibration,seed_offset=1000000L,verbose=FALSE)
    cutoff_EPC2 <- find_cutoff(calibration_EPC2$posterior_prob)
    calibration_summary <- data.frame(method=c('EPC1','EPC2'),
      cutoff=c(cutoff_EPC1,cutoff_EPC2),
      calibration_rejection=c(mean(calibration_EPC1$posterior_prob>cutoff_EPC1),
                              mean(calibration_EPC2$posterior_prob>cutoff_EPC2)))
    print(calibration_summary,row.names=FALSE)
    if (use_calibrated_cutoff) {
      cat('These cutoffs remain fixed across all eight scenarios.\n')
    } else {
      cat('Evaluation uses the source cutoff',source_cutoff,'in all eight scenarios (use_calibrated_cutoff is FALSE).\n')
    }
    eval_cutoff_EPC1 <- if (use_calibrated_cutoff) cutoff_EPC1 else source_cutoff
    eval_cutoff_EPC2 <- if (use_calibrated_cutoff) cutoff_EPC2 else source_cutoff
  }
  ntrial <- if(scenario==1L) ntrial_null else ntrial_other
  cat('Evaluation trials:',ntrial,'\nEPC1\n')
  EPC1 <- normal_cov_logistic_elastic(n0,x0,cov0_1,cov0_2,nc,uc,sigc,pc_1,
    cu,csig,nt,ut,sigt,eval_cutoff_EPC1,a,b,c=1,ntrial=ntrial)
  cat('EPC2\n')
  EPC2 <- normal_cov_step_elastic(T1,n0,x0,cov0_1,cov0_2,nc,uc,sigc,pc_1,
    cu,csig,nt,ut,sigt,eval_cutoff_EPC2,ntrial=ntrial)
  results <- rbind(results,data.frame(scenario=scenario,ntrial=ntrial,
    EPC1_percent=100*EPC1$prob.rej,EPC1_PESS=EPC1$EHSS,
    EPC2_percent=100*EPC2$prob.rej,EPC2_PESS=EPC2$EHSS))
}
cat('\nAll eight scenarios (efficacy percentages):\n')
cat('Evaluation cutoffs: EPC1 =',eval_cutoff_EPC1,'; EPC2 =',eval_cutoff_EPC2,'\n')
print(results,row.names=FALSE,digits=5)
