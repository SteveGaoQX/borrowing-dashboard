source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B1 PS-integrated power prior smoke test. Two DIFFERENT methods share this row and are run separately:
#  (1) psrwe_powerp (Wang et al. 2019 / Lu et al. 2022): PS strata + a total borrowing budget A split across strata;
#      fixed power parameter a_s = min(1, A * proportion_s / n_ext,s) per stratum; precompiled rstan model
#      `powerpsbinary`. Input: examples/datasets/synthetic_pscl_imbalanced_v1 (150 current, 300 external, binary).
#      Check: with a fixed a_s the stratum posterior is conjugate, Beta(1 + a_s x0 + x1, 1 + a_s (n0 - x0) + n1 - x1),
#      so the MCMC means must match the closed form within Monte Carlo error.
#  (2) beastt (Psioda et al. 2025): ATT inverse-probability weights e/(1-e) on every external control, IPW power
#      prior, 50/50 robust mixture with a vague component.
#      (2a) binary, same dataset, Beta(0.5, 0.5) initial prior; closed-form check of the power prior and posterior.
#      (2b) time-to-event, simulated (75 + 75 current, 200 external; exponential times, administrative censoring):
#           Laplace-approximated Weibull IPW power prior -> robustify_mvnorm -> calc_post_weibull (precompiled rstan
#           model `weibullpost`, 1 chain, 2000 iterations). Check: the Laplace mode against an unpenalised weighted
#           Weibull fit from survival::survreg (the initial priors are vague, so the two should nearly coincide).
ROW <- "B1"; CHOSEN <- "psrwe::psrwe_powerp (binary/continuous) + beastt (IPW power prior; binary/normal/Weibull)"
set.seed(20261019)
num <- list(); errs <- character()

## ---- (1) psrwe_powerp, binary ------------------------------------------------------------------------
r1 <- tryCatch({
  suppressPackageStartupMessages(library(psrwe))
  d <- utils::read.csv(file.path(SMOKE_ROOT, "examples", "datasets", "synthetic_pscl_imbalanced_v1.participants.csv"))
  d$grp <- as.integer(d$source == "current")
  covs <- c("x1", "x2", "x3", "x4"); A <- 40
  ps  <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                   ps_method = "logistic", nstrata = 5, trim_ab = "both", stra_ctl_only = TRUE)
  bor <- psrwe_borrow(ps, total_borrow = A, method = "distance")
  fit <- suppressWarnings(psrwe_powerp(bor, v_outcome = "outcome", outcome_type = "binary", prior_type = "fixed",
                                       chains = 2, iter = 1000, warmup = 500, refresh = 0, seed = 11))
  sm <- rstan::summary(fit$stan_rst$ctl_post, pars = "thetas")$summary
  bd <- bor$data; st <- as.integer(bd[["_strata_"]]); y <- bd$outcome
  cc <- bd[["_grp_"]] == 1 & bd[["_arm_"]] == 0; ex <- bd[["_grp_"]] == 0
  bt <- bor$Borrow
  cf <- vapply(seq_len(nrow(bt)), function(k) {
    x1 <- sum(y[cc & st %in% k]); n1 <- sum(cc & st %in% k); x0 <- sum(y[ex & st %in% k]); n0 <- sum(ex & st %in% k)
    a <- if (n0 == 0) 0 else min(1, A * bt$Proportion[k] / n0)
    (1 + a * x0 + x1) / (2 + a * n0 + n1)
  }, numeric(1))
  z <- abs(sm[, "mean"] - cf) / sm[, "se_mean"]
  wc <- bt$N_Cur_CTL / sum(bt$N_Cur_CTL)
  num$psrwe_total_borrow <- A
  num$psrwe_a_s <- bt$Alpha
  num$psrwe_stratum_post_mean_mcmc <- unname(sm[, "mean"])
  num$psrwe_stratum_post_mean_closed_form <- cf
  num$psrwe_max_abs_z_mcmc_vs_closed_form <- max(z)
  ov <- function(x, j) unname(as.matrix(x)[1, j])   # Overall_Estimate is a 1-row matrix in psrwe 3.2-2
  num$psrwe_p_control_post_mean <- ov(fit$Control$Overall_Estimate, "Mean")
  num$psrwe_p_control_closed_form <- sum(wc * cf)
  num$psrwe_p_control_post_sd <- ov(fit$Control$Overall_Estimate, "StdErr")
  num$psrwe_risk_difference_post_mean <- ov(fit$Effect$Overall_Estimate, "Mean")
  num$psrwe_max_rhat <- max(sm[, "Rhat"])
  if (max(z) > 4.5) stop(sprintf("psrwe_powerp stratum means differ from the conjugate closed form by %.1f MCSE", max(z)))
  "ok"
}, error = function(e) { errs <<- c(errs, paste("psrwe_powerp:", conditionMessage(e))); "failed" })

## ---- (2a) beastt, binary --------------------------------------------------------------------------------
r2a <- tryCatch({
  suppressPackageStartupMessages({library(beastt); library(distributional)})
  d <- utils::read.csv(file.path(SMOKE_ROOT, "examples", "datasets", "synthetic_pscl_imbalanced_v1.participants.csv"))
  ic <- d[d$source == "current" & d$arm == "control", ]; ec <- d[d$source == "historical", ]
  pso <- calc_prop_scr(internal_df = ic, external_df = ec, id_col = id, model = ~ x1 + x2 + x3 + x4)
  pp  <- calc_power_prior_beta(pso, response = outcome, prior = dist_beta(0.5, 0.5))
  # independent recomputation of the IPW power prior
  all <- rbind(transform(ic, g = 1), transform(ec, g = 0))
  e <- stats::glm(g ~ x1 + x2 + x3 + x4, family = stats::binomial(), data = all)$fitted.values[all$g == 0]
  w <- e / (1 - e)
  pa <- parameters(pp)
  diff_pp <- max(abs(c(pa$shape1, pa$shape2) - c(0.5 + sum(w * ec$outcome), 0.5 + sum(w * (1 - ec$outcome)))))
  mix <- dist_mixture(informative = pp, vague = dist_beta(0.5, 0.5), weights = c(0.5, 0.5))
  post <- calc_post_beta(ic, response = outcome, prior = mix)
  x <- sum(ic$outcome); n <- nrow(ic)
  a <- c(pa$shape1, 0.5); b <- c(pa$shape2, 0.5)
  lw <- log(0.5) + lbeta(a + x, b + n - x) - lbeta(a, b); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  cf_mean <- sum(pw * (a + x) / (a + b + n))
  num$beastt_bin_sum_ipw <- sum(w)
  num$beastt_bin_power_prior_beta <- c(pa$shape1, pa$shape2)
  num$beastt_bin_power_prior_absdiff_vs_recomputed <- diff_pp
  num$beastt_bin_post_mean_p_control <- mean(post)
  num$beastt_bin_post_mean_closed_form <- cf_mean
  num$beastt_bin_post_weight_informative_closed_form <- pw[1]
  if (diff_pp > 1e-8 || abs(mean(post) - cf_mean) > 1e-8) stop("beastt binary power prior / posterior differ from the closed form")
  "ok"
}, error = function(e) { errs <<- c(errs, paste("beastt binary:", conditionMessage(e))); "failed" })

## ---- (2b) beastt, time-to-event (Weibull) ----------------------------------------------------------------
r2b <- tryCatch({
  suppressPackageStartupMessages({library(beastt); library(distributional); library(survival)})
  set.seed(20261019)   # psrwe 3.2-2's psrwe_powerp(seed =) leaves the global RNG reseeded, so reseed before simulating
  sim <- function(n, trt, ext) {
    x1 <- stats::rnorm(n, if (ext) 0.5 else 0); x2 <- stats::rbinom(n, 1, if (ext) 0.55 else 0.4); x3 <- stats::rnorm(n)
    haz <- 0.05 * exp(0.3 * x1 + 0.4 * x2 + 0.2 * x3 - 0.4 * trt)
    t_ev <- stats::rexp(n, haz); cens <- stats::runif(n, 18, 30)          # administrative censoring 18-30 months
    data.frame(x1, x2, x3, trt, y = pmin(t_ev, cens), event = as.integer(t_ev <= cens))
  }
  ic <- sim(75, 0, FALSE); it <- sim(75, 1, FALSE); ec <- sim(200, 0, TRUE)
  ic$id <- seq_len(75); it$id <- 75 + seq_len(75); ec$id <- 1000 + seq_len(200)
  pso <- calc_prop_scr(internal_df = ic, external_df = ec, id_col = id, model = ~ x1 + x2 + x3)
  pp  <- calc_power_prior_weibull(pso, response = y, event = event, intercept = dist_normal(0, 10), shape = 50,
                                  approximation = "Laplace")
  mu <- parameters(pp)$mu[[1]]
  wts <- pso$external_df$`___weight___`
  sr <- survival::survreg(Surv(y, event) ~ 1, data = ec, weights = wts, dist = "weibull")
  mle <- c(log_alpha = -log(sr$scale), beta0 = -unname(stats::coef(sr)[1]))
  mix <- robustify_mvnorm(pp, sum(ec$event), weights = c(0.5, 0.5))
  pc <- suppressWarnings(calc_post_weibull(ic, response = y, event = event, prior = mix, analysis_time = 12,
                                           iter = 2000, warmup = 1000, chains = 1, seed = 7))
  vague <- dist_multivariate_normal(mu = list(mix_means(mix)[[2]]), sigma = list(mix_sigmas(mix)[[2]]))
  pt <- suppressWarnings(calc_post_weibull(it, response = y, event = event, prior = vague, analysis_time = 12,
                                           iter = 2000, warmup = 1000, chains = 1, seed = 8))
  sc <- rstan::extract(pc, pars = "survProb")$survProb[, 1]; stt <- rstan::extract(pt, pars = "survProb")$survProb[, 1]
  km <- summary(survival::survfit(Surv(y, event) ~ 1, data = ic), times = 12)$surv
  num$beastt_tte_events_internal_control <- sum(ic$event); num$beastt_tte_events_external <- sum(ec$event)
  num$beastt_tte_sum_ipw <- sum(wts)
  num$beastt_tte_laplace_mode <- unname(mu)
  num$beastt_tte_weighted_survreg_mle <- unname(mle)
  num$beastt_tte_mode_vs_mle_maxabs <- max(abs(mu - mle))
  num$beastt_tte_S_C12_post_mean <- mean(sc); num$beastt_tte_S_C12_km_current_only <- km
  num$beastt_tte_S_T12_post_mean <- mean(stt)
  num$beastt_tte_P_ST12_gt_SC12 <- mean(stt > sc)
  if (max(abs(mu - mle)) > 0.02) stop(sprintf("Laplace mode differs from weighted survreg MLE by %.3g", max(abs(mu - mle))))
  "ok"
}, error = function(e) { errs <<- c(errs, paste("beastt TTE:", conditionMessage(e))); "failed" })

parts <- c(psrwe_powerp_binary = r1, beastt_binary = r2a, beastt_weibull = r2b)
num$parts <- as.list(parts)
num$beastt_version <- tryCatch(as.character(packageVersion("beastt")), error = function(e) NA)
status <- if (all(parts == "ok")) "ok" else "failed"
summary <- if (status == "ok") sprintf(paste0(
  "psrwe_powerp binary A=40: p_control post mean %.4f (closed form %.4f, max |z| %.2f); ",
  "beastt binary IPW-PP+RMP: p_control %.4f (closed form match); beastt Weibull: Laplace mode within %.1e of weighted survreg, S_C(12) %.3f"),
  num$psrwe_p_control_post_mean, num$psrwe_p_control_closed_form, num$psrwe_max_abs_z_mcmc_vs_closed_form,
  num$beastt_bin_post_mean_p_control, num$beastt_tte_mode_vs_mle_maxabs, num$beastt_tte_S_C12_post_mean) else
  paste("failed parts:", paste(names(parts)[parts != "ok"], collapse = ", "))
smoke_write(ROW, CHOSEN, "psrwe", status, summary, numbers = num, error = if (length(errs)) paste(errs, collapse = " | ") else NULL)
