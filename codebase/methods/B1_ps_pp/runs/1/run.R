# B1 runs/1: psrwe_powerp with fixed power parameters against closed forms, binary and continuous.
#   cd codebase/methods/B1_ps_pp/runs/1 && Rscript run.R      (about 5 min)
# Data: examples/datasets synthetic_pscl_imbalanced_v1 (binary) and synthetic_pscl_continuous_imbalanced_v1 (continuous):
# 150 current patients (RCT, both arms) and 300 external controls. psrwe_est: logistic PS on x1-x4, 5 strata on the current
# controls, trimming both sides; psrwe_borrow: A = 0, 40, 150 split by overlap (distance); prior_type "fixed".
# With fixed a_s = min(1, A r_s / n0_s) each stratum's posterior has a closed form:
#  - binary (powerpsbinary.stan): Beta(1 + a x0 + x1, 1 + a (n0 - x0) + n1 - x1); treated arm Beta(1 + x1, 1 + n1 - x1);
#  - continuous (powerps.stan): see post_cont() in common.R (one-dimensional integral over the stratum SD).
# MCMC: 4 chains x 4000 iterations (2000 warm-up), seed 11. Means are compared in Monte Carlo SEs (|z| <= 4); SDs in SEs
# of an SD, sqrt(kurtosis - 1) sd / (2 sqrt(ESS)) with ESS that of (theta - mean)^2 (the ESS of the mean is larger than
# the number of draws here and would understate it). Last: the continuous model when A > 0 but a stratum gets a_s = 0.
source("../common.R"); suppressPackageStartupMessages(library(psrwe))
COVS <- c("x1", "x2", "x3", "x4"); AS <- c(0, 40, 150)
fit_pp <- function(bor, type) suppressWarnings(psrwe_powerp(bor, v_outcome = "outcome", outcome_type = type, prior_type = "fixed",
                                                             chains = 4, iter = 4000, warmup = 2000, refresh = 0, seed = 11))
stan_sum <- function(f, arm) rstan::summary(f$stan_rst[[arm]], pars = c("thetas", "theta"))$summary
sd_se <- function(f, arm) {                 # Monte Carlo SE of each stratum's posterior SD
  th <- rstan::extract(f$stan_rst[[arm]], "thetas", permuted = FALSE)        # iterations x chains x strata
  apply(th, 3, function(x) { m <- mean(x); q <- (x - m)^2; s2 <- mean(q)
    sqrt(max(mean(q^2) / s2^2 - 1, 0)) * sqrt(s2) / (2 * sqrt(rstan::ess_bulk(q))) })
}
by_stratum <- function(bor) {               # per stratum: current controls, current treated, external outcomes
  bd <- bor$data; bd <- bd[!is.na(bd[["_strata_"]]), ]; s <- as.integer(bd[["_strata_"]]); y <- bd$outcome
  lapply(seq_along(levels(bd[["_strata_"]])), function(k) list(
    c = y[s == k & bd[["_grp_"]] == 1 & bd[["_arm_"]] == 0], t = y[s == k & bd[["_grp_"]] == 1 & bd[["_arm_"]] == 1],
    e = y[s == k & bd[["_grp_"]] == 0]))
}
alpha_rule <- function(bor, A) { n0 <- bor$Borrow$N_RWD; ifelse(n0 == 0, 0, pmin(1, A * bor$Borrow$Proportion / n0)) }
info <- list()
for (type in c("binary", "continuous")) {
  d <- read_ds(if (type == "binary") "synthetic_pscl_imbalanced_v1" else "synthetic_pscl_continuous_imbalanced_v1")
  ps <- psrwe_est(d, v_covs = COVS, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                  ps_method = "logistic", nstrata = 5, trim_ab = "both", stra_ctl_only = TRUE)
  for (A in AS) {
    bor <- psrwe_borrow(ps, total_borrow = A, method = "distance"); a <- alpha_rule(bor, A); st <- by_stratum(bor)
    f <- fit_pp(bor, type); sc <- stan_sum(f, "ctl_post"); stt <- stan_sum(f, "trt_post"); k <- seq_along(st)
    if (type == "binary") {
      ref_c <- t(sapply(k, function(j) { al <- 1 + a[j] * sum(st[[j]]$e) + sum(st[[j]]$c); be <- 1 + a[j] * sum(1 - st[[j]]$e) + sum(1 - st[[j]]$c)
        c(mean = al / (al + be), sd = sqrt(al * be / ((al + be)^2 * (al + be + 1)))) }))
      ref_t <- t(sapply(k, function(j) { al <- 1 + sum(st[[j]]$t); be <- 1 + sum(1 - st[[j]]$t); c(mean = al / (al + be), sd = sqrt(al * be / ((al + be)^2 * (al + be + 1)))) }))
    } else {
      ref_c <- t(sapply(k, function(j) if (A > 0) post_cont(st[[j]]$c, mean(st[[j]]$e), sd(st[[j]]$e)^2 / (a[j] * length(st[[j]]$e))) else post_cont(st[[j]]$c, 0, 1e6)))
      ref_t <- t(sapply(k, function(j) post_cont(st[[j]]$t, 0, 1e6)))
    }
    w <- bor$Borrow$N_Cur_CTL / sum(bor$Borrow$N_Cur_CTL)
    lab <- sprintf("%s, A = %g", type, A)
    cmp(paste0(lab, ": a_s used by psrwe = min(1, A r_s / n0_s)"), bor$Borrow$Alpha, a, 1e-12)
    zchk(paste0(lab, ": control stratum means = closed form (z)"), (sc[k, "mean"] - ref_c[, "mean"]) / sc[k, "se_mean"])
    zchk(paste0(lab, ": control stratum SDs = closed form (z)"), (sc[k, "sd"] - ref_c[, "sd"]) / sd_se(f, "ctl_post"))
    zchk(paste0(lab, ": control overall mean = sum w_s E(theta_s) (z)"), (sc["theta", "mean"] - sum(w * ref_c[, "mean"])) / sc["theta", "se_mean"])
    zchk(paste0(lab, ": treated stratum means, no borrowing (z)"), (stt[k, "mean"] - ref_t[, "mean"]) / stt[k, "se_mean"])
    info[[lab]] <- list(a_s = a, control_mean = unname(sc["theta", "mean"]), control_mean_closed_form = sum(w * ref_c[, "mean"]),
                        max_rhat = max(c(sc[, "Rhat"], stt[, "Rhat"])))
  }
}
# continuous, A = 40 with min_n0 = 40: strata 2-5 have fewer than 40 external patients, so r_s = 0 and a_s = 0 there while
# A > 0; powerps.stan then sets the prior SD to SD0 / sqrt(a_s n0) = 0 for those strata
d <- read_ds("synthetic_pscl_continuous_imbalanced_v1")
ps <- psrwe_est(d, v_covs = COVS, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                ps_method = "logistic", nstrata = 5, trim_ab = "both", stra_ctl_only = TRUE)
bor0 <- suppressWarnings(psrwe_borrow(ps, total_borrow = 40, method = "distance", min_n0 = 40))
out <- capture.output(msg <- tryCatch({ f0 <- fit_pp(bor0, "continuous"); "ran" }, error = function(e) conditionMessage(e)))
sd_prior <- with(psrwe:::get_stan_data(bor0, "outcome", "fixed", FALSE)$ctl, {     # as powerps.stan computes it
  a <- ifelse(N0 == 0, 0, pmin(1, A * RS / N0)); ifelse(a == 0, 0, SD0 / sqrt(a * N0)) })
cmp("continuous, A = 40, a_s = 0 in strata 2-5: psrwe_powerp returns a posterior", as.integer(msg != "ran"), 0, 0)
finish(list(fits = info, zero_a_case = list(a_s = bor0$Borrow$Alpha, error = msg, prior_sd = sd_prior, stan = unique(trimws(grep("Error|Initial", out, value = TRUE))))))
