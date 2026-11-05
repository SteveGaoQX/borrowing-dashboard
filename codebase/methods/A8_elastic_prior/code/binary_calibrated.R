#---------------------------------------------------------------------------------#
# This file includes R code for implementing the Elastic Prior                    #
# in two arms superiority trial with binary endpoint based on one analysis.       #
# Four functions are included:                                                    #
# 1) T_distr() for generating the distribution of congruence measure T in the     #
#    homogeneous case                                                             #
# 2) decide_para() for determining tuning parameter a and b in logistic elastic   #
#    function                                                                     #
# 3) binary_logistic_elastic() for generating operating characteristics of EP1,   #
#    including probability of claiming efficacy, prior effective sample size      #
# 4) binary_step_elastic() for generating operating characteristics of EP2,       #
#    including probability of claiming efficacy, prior effective sample size      #
#---------------------------------------------------------------------------------#


### return KS distribution under homogeneous and heterogeneous ###
# Inputs:
# x0: historical data
# n0: sample size for historical data
# nc: sample size for control arm
# R: number of simulations
T_distr <- function(x0, n0, nc, R=50000){
  set.seed(2)
  p0 <- x0/n0
  K <- numeric(R)
  for (i in 1:R) {
    y <- rbinom(1, nc, p0)
    phat <- (x0 + y)/(n0 + nc)
    obs <- cbind(c(x0, y), c(n0-x0, nc-y))
    exc <- cbind(c(n0, nc)*phat, c(n0, nc)*(1-phat))
    Ka <- max(n0, nc)^(-1/4)*sum((obs-exc)^2/exc)
    K[i] <- Ka
  }
  return(K)
}

#-----Function to decide tuning parameter a and b in logistic elastic function------------#
# Inputs:
# x0: historical data
# n0: sample size for historical data
# nc: sample size for control arm
# gamma: clinically highly meaningful difference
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
decide_para <- function(x0, n0, nc, gamma, q1, q2, c, small, large, R=50000){
  set.seed(2)
  p0 <- x0/n0
  if(p0-gamma<0){
    p <- c(p0, p0 + gamma)
  }else if(p0 + gamma>1){
    p <- c(p0, p0 - gamma)
  }else{
    p <- c(p0, p0 - gamma, p0 + gamma)
  }
  K <- matrix(NA, R, length(p))
  for (i in 1:R) {
    for (j in 1:length(p)) {
      y <- rbinom(1, nc, p[j])
      phat <- (x0 + y)/(n0 + nc)
      obs <- cbind(c(x0, y), c(n0-x0, nc-y))
      exc <- cbind(c(n0, nc)*phat, c(n0, nc)*(1-phat))
      Ka <- max(n0, nc)^(-1/4)*sum((obs-exc)^2/exc)
      K[i,j] <- Ka
    }
  }
  if(length(p)==2){
    quant1 <- quantile(K[,1], probs = q1)
    quant2 <- quantile(K[,2], probs = q2)
    K_homo <- quant1
    K_hete <- quant2
  }else{
    quant1 <- quantile(K[,1], probs = q1)
    quant2 <- quantile(K[,2], probs = q2)
    quant3 <- quantile(K[,3], probs = q2)
    K_homo <- quant1
    K_hete <- min(quant2, quant3)
  }
  b <- log((1-large)*small/((1-small)*large))/((log(K_homo))^c-(log(K_hete))^c)
  a <- log((1-large)/large)-b*(log(K_homo))^c
  return(list(a=a, b=b))
}

#-----Function to obtain the operating characteristics of EP1-------------------#
# Inputs:
# a: calibrated parameter obtained from decide_para()
# b: calibrated parameter obtained from decide_para()
# c: pre-specified tuning parameter in elastic function, fixed by c=1
# n0: sample size for historical data
# x0: historical data
# nc: sample size for control arm
# pc: response rate for control arm
# nt: sample size for treatment arm
# pt: response rate for treatment arm
# cutoff: the probability cutoff, calibrated through simulations
# t_alpha: parameter in Beta prior of response rate for treatment arm
# t_beta: parameter in Beta prior of response rate for treatment arm
# c_alpha: parameter in Beta prior of response rate for control arm
# c_beta: parameter in Beta prior of response rate for control arm
# ntrial: number of simulated trial
#
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
binary_logistic_elastic <- function(a, b, c, n0, x0, nc, pc, nt, pt, cutoff, t_alpha, t_beta, c_alpha, c_beta, ntrial){
  rej_null <- 0
  ess <- NULL
  for (trial in 1:ntrial) {
    set.seed(trial+100)
    # generate control data
    xc <- rbinom(1, nc, pc)
    # calculate g(t)
    phat <- (x0 + xc)/(n0 + nc)
    O <- cbind(c(x0, xc), c(n0-x0, nc-xc))
    E <- cbind(c(n0, nc) * phat, c(n0, nc) * (1 - phat))
    T <- max(n0, nc)^(-1/4)*sum((O - E)^2/E)
    gt <- 1/(1+exp(a + b*(log(T))^c))
    if(gt < 0.01) gt <- 0.01
    # record prior effective sample size
    ess <- c(ess, gt*n0)
    # obtain posterior sample for control arm
    c_pa1 <- (c_alpha + x0)*gt + xc
    c_pa2 <- (c_beta + n0 - x0)*gt + nc - xc
    pc_post <- rbeta(10000, c_pa1, c_pa2)
    # get posterior sample for treatment arm
    xt <- rbinom(1, nt, pt)
    pt_post <- rbeta(10000, t_alpha + xt, t_beta + nt - xt)
    # probability that treatment is superior to control
    pp <- mean(pt_post > pc_post)
    if(pp > cutoff){
      rej_null <- rej_null + 1
    }
  }
  prob.rej <- rej_null/ntrial
  EHSS <- mean(ess)
  cat("probability of claiming efficacy is", prob.rej, "\n")
  cat("prior effective sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  invisible(list(prob.rej=prob.rej, EHSS=EHSS))
}

#-----Function to obtain the operating characteristics of EP2-------------------#
# Inputs:
# T1: q1th percentile of congruence measure T in the homogeneous case
# n0: sample size for historical data
# x0: historical data
# nc: sample size for control arm
# pc: response rate for control arm
# nt: sample size for treatment arm
# pt: response rate for treatment arm
# cutoff: the probability cutoff, calibrated through simulations
# t_alpha: parameter in Beta prior of response rate for treatment arm
# t_beta: parameter in Beta prior of response rate for treatment arm
# c_alpha: parameter in Beta prior of response rate for control arm
# c_beta: parameter in Beta prior of response rate for control arm
# ntrial: number of simulated trial
#
# Outputs:
# prob.rej: probability of claiming efficacy
# EHSS: prior effective sample size
binary_step_elastic <- function(T1, n0, x0, nc, pc, nt, pt, cutoff, t_alpha, t_beta, c_alpha, c_beta, ntrial){
  rej_null <- 0
  ess <- NULL
  for (trial in 1:ntrial) {
    set.seed(trial+100)
    # generate control data
    xc <- rbinom(1, nc, pc)
    # calculate g(t)
    phat <- (x0 + xc)/(n0 + nc)
    O <- cbind(c(x0, xc), c(n0-x0, nc-xc))
    E <- cbind(c(n0, nc) * phat, c(n0, nc) * (1 - phat))
    T <- max(n0, nc)^(-1/4)*sum((O - E)^2/E)
    # obtain posterior sample for control arm
    if(T <= T1){
      gt <- 1
      c_pa1 <- (c_alpha + x0)*gt + xc
      c_pa2 <- (c_beta + n0 - x0)*gt + nc - xc
      pc_post <- rbeta(10000, c_pa1, c_pa2)
    }else{
      gt <- 0
      pc_post <- rbeta(10000, c_alpha + xc, c_beta + nc - xc)
    }
    # record prior effective sample size
    ess <- c(ess, gt*n0)
    # get posterior sample for treatment arm
    xt <- rbinom(1, nt, pt)
    pt_post <- rbeta(10000, t_alpha + xt, t_beta + nt - xt)
    # probability that treatment is superior to control
    pp <- mean(pt_post > pc_post)
    if(pp > cutoff){
      rej_null <- rej_null + 1
    }
  }
  prob.rej <- rej_null/ntrial
  EHSS <- mean(ess)
  cat("probability of claiming efficacy is", prob.rej, "\n")
  cat("prior effective sample size is", formatC(EHSS, digits = 2, format = "f"), sep = " ", "\n")
  invisible(list(prob.rej=prob.rej, EHSS=EHSS))
}

#-----NEW: calibrate the efficacy cutoff under baseline agreement--------------#
# The original calculations above are unchanged; trial functions now also
# return their printed results invisibly for the final summary table.
# method: "EP1" for logistic borrowing, "EP2" for step borrowing.
# p_null: common control/treatment response probability under the baseline null.
# a,b,c / T1: borrowing parameters already obtained from decide_para / T_distr.
# n0,x0,nc,nt and Beta-prior parameters have the same meanings as above.
# ntrial: number of null calibration trials (10000).
# alpha: target type I error (0.05).
# seed_offset: calibration seeds differ from the original evaluation seeds.
# Output: empirical (1-alpha) quantile of posterior superiority probabilities.
# This implements the paper's approximate error-rate criterion; its exact
# calibration seeds and quantile convention were not supplied. We use R's
# default quantile convention (type 7). Ties can make rejection less than alpha.
find_cutoff <- function(method, n0, x0, nc, nt, p_null,
                        a=NULL, b=NULL, c=1, T1=NULL,
                        t_alpha=0.1, t_beta=0.1, c_alpha=0.1, c_beta=0.1,
                        ntrial=10000, alpha=0.05, seed_offset=1000000){
  stopifnot(method %in% c("EP1", "EP2"), ntrial > 0, alpha > 0, alpha < 1)
  probabilities <- numeric(ntrial)
  for (trial in 1:ntrial) {
    set.seed(trial+seed_offset)
    # Same control count, Pearson statistic and borrowing formulas as above.
    xc <- rbinom(1, nc, p_null)
    phat <- (x0 + xc)/(n0 + nc)
    O <- cbind(c(x0, xc), c(n0-x0, nc-xc))
    E <- cbind(c(n0, nc) * phat, c(n0, nc) * (1 - phat))
    T <- max(n0, nc)^(-1/4)*sum((O - E)^2/E)
    if(method == "EP1"){
      gt <- 1/(1+exp(a + b*(log(T))^c))
      if(gt < 0.01) gt <- 0.01
    }else{
      gt <- if(T <= T1) 1 else 0
    }
    if(method == "EP1" || gt == 1){
      c_pa1 <- (c_alpha + x0)*gt + xc
      c_pa2 <- (c_beta + n0 - x0)*gt + nc - xc
      pc_post <- rbeta(10000, c_pa1, c_pa2)
    }else{
      pc_post <- rbeta(10000, c_alpha + xc, c_beta + nc - xc)
    }
    # Preserve the original order: control posterior, treatment count,
    # treatment posterior, then posterior superiority probability.
    xt <- rbinom(1, nt, p_null)
    pt_post <- rbeta(10000, t_alpha + xt, t_beta + nt - xt)
    probabilities[trial] <- mean(pt_post > pc_post)
  }
  cutoff <- unname(quantile(probabilities, probs=1-alpha, type=7))
  cat(method, "computed efficacy cutoff:", format(cutoff, digits=10), "\n")
  cat("Calibration rejection rate:", mean(probabilities > cutoff), "\n")
  return(cutoff)
}

#-----Execution settings------------------------------------------------------#
# Full simulation counts by default; quick mode is only an execution check.
quick <- FALSE
ntrial_calibration <- if (quick) 100L else 10000L
ntrial_null <- if (quick) 100L else 10000L
ntrial_other <- if (quick) 100L else 1000L

# historical data and current sample sizes
n0 <- 100
nc <- 40
nt <- 80

# All eight scenarios from Table 2. Historical successes are fixed at n0*p0.
scenarios <- data.frame(scenario=1:8,
  historical_rate=c(.4,.4,.35,.42,.16,.10,.6,.6),
  control_rate=rep(.4,8),
  treatment_rate=c(.4,.6,.55,.6,.4,.4,.55,.6))
cat(if (quick) "QUICK CHECK" else "FULL RUN", "- calibration trials:",
    ntrial_calibration, "null trials:", ntrial_null,
    "other scenario trials:", ntrial_other, "\n")
results <- data.frame()
for (scenario in scenarios$scenario) {
  p0 <- scenarios$historical_rate[scenario]
  x0 <- round(n0*p0)
  pc <- scenarios$control_rate[scenario]
  pt <- scenarios$treatment_rate[scenario]
  cat("\n----------------------------------------\n")
  cat("Scenario", scenario, ": historical rate =", p0,
      ", control rate =", pc, ", treatment rate =", pt, "\n")

  ## obtain calibrated a and b in smooth elastic function
  para <- decide_para(x0, n0, nc, gamma=0.24, q1=0.9, q2=0.1,
                      c=1, small=0.01, large=0.99, R=50000)
  a <- para$a
  b <- para$b
  ## obtain q1th percentile of congruence measure T for the step function
  K <- T_distr(x0, n0, nc, R=50000)
  T1 <- quantile(K, 0.91)

  # Calibrate efficacy cutoffs once at the baseline null, then keep them fixed.
  if (scenario == 1L) {
    cutoff_ep1 <- find_cutoff("EP1", n0, x0, nc, nt, p_null=0.4,
                             a=a, b=b, ntrial=ntrial_calibration)
    cutoff_ep2 <- find_cutoff("EP2", n0, x0, nc, nt, p_null=0.4,
                             T1=T1, ntrial=ntrial_calibration)
  }
  ntrial <- if (scenario == 1L) ntrial_null else ntrial_other
  cat("Number of trials:", ntrial, "\n\nEP1\n")
  EP1 <- binary_logistic_elastic(a, b, c=1, n0, x0, nc, pc, nt, pt,
    cutoff=cutoff_ep1, t_alpha=0.1, t_beta=0.1, c_alpha=0.1, c_beta=0.1,
    ntrial=ntrial)
  cat("\nEP2\n")
  EP2 <- binary_step_elastic(T1, n0, x0, nc, pc, nt, pt,
    cutoff=cutoff_ep2, t_alpha=0.1, t_beta=0.1, c_alpha=0.1, c_beta=0.1,
    ntrial=ntrial)
  results <- rbind(results, data.frame(scenario=scenario,
    historical_rate=p0, control_rate=pc, treatment_rate=pt, ntrial=ntrial,
    EP1_percent=100*EP1$prob.rej, EP1_PESS=EP1$EHSS,
    EP2_percent=100*EP2$prob.rej, EP2_PESS=EP2$EHSS))
}

cat("\nAll eight scenarios: percentage of claiming efficacy and PESS\n")
cat("Fixed efficacy cutoffs: EP1 =", cutoff_ep1, "; EP2 =", cutoff_ep2, "\n")
# Keep unrounded numeric values in results; round only the printed table.
summary_table <- results[, c("scenario", "ntrial", "EP1_percent", "EP1_PESS",
                              "EP2_percent", "EP2_PESS")]
summary_table[, c("EP1_percent", "EP1_PESS", "EP2_percent", "EP2_PESS")] <-
  round(summary_table[, c("EP1_percent", "EP1_PESS", "EP2_percent", "EP2_PESS")], 2)
print(summary_table, row.names=FALSE)
