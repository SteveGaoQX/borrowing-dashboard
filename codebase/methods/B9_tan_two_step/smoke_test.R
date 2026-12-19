source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B9 — Tan et al. (2022) frequentist two-step hybrid control arm. Smoke test, round 1 (2026-10-19).
#
# The authors released no code, so the code is IN-HOUSE (see code/SOURCE.md):
#   chosen : TAN_method() from code/TAN_method.R (Cox model in both steps; Steve's RWD_survival / multi_type_data code).
# The exponential closed-form version (run_M6_TAN.R, an MDS-1 reference written for StatsBench) was removed on
# 2026-12-18 at Steve's request: the platform keeps the Cox version only.
#
# Data: simulated here. 150 treated + 75 concurrent controls + 150 external controls, covariates X1 (normal), X2 (binary),
# X3 (normal), exponential event times, administrative censoring at uniform(24, 48) months of follow-up. External
# controls have a hazard multiplier of 1.10 (mild drift) and a shifted X1 distribution. Covariates are generated but, as in
# the paper (Section 2.2), the two-step models do not adjust for them: covariate balance is a prerequisite, not part of
# the method.
row_id <- "B9"; chosen <- "TAN_method (in-house, Cox two-step, code/TAN_method.R)"; pkg <- "survival"
res <- tryCatch({
  suppressPackageStartupMessages({ library(survival); library(dplyr) })
  code_dir <- file.path(SMOKE_DIR, "code")

  ## ---- simulate ------------------------------------------------------------------------------
  set.seed(20261019)
  n_trt <- 150L; n_ctl <- 75L; n_ext <- 150L
  sim_arm <- function(n, Z, E, x1_mean, drift) {
    X1 <- rnorm(n, x1_mean); X2 <- rbinom(n, 1, 0.5); X3 <- rnorm(n)
    rate <- 0.05 * exp(0.3 * X1 - 0.4 * X2 + 0.2 * X3 + log(0.70) * Z + log(drift) * E)
    t_event <- rexp(n, rate); fu <- runif(n, 24, 48)
    data.frame(time = pmin(t_event, fu), event = as.integer(t_event <= fu), Z = Z, E = E, X1 = X1, X2 = X2, X3 = X3)
  }
  d <- rbind(sim_arm(n_trt, 1L, 0L, 0, 1), sim_arm(n_ctl, 0L, 0L, 0, 1), sim_arm(n_ext, 0L, 1L, 0.3, 1.10))
  d$A <- d$Z

  ## ---- step-1 guard (TAN_method() itself does not check) -------------------------------------------
  ## With zero events in either control group, beta_ext is undefined and coxph returns a diverging coefficient
  ## with a normal-looking weight, so check before calling TAN_method() and report "undefined_step1".
  step1_status <- function(dd) {
    ev <- tapply(dd$event[dd$Z == 0], factor(dd$E[dd$Z == 0], levels = c(0, 1)), sum)
    if (any(is.na(ev)) || any(ev == 0)) "undefined_step1" else "ok"
  }
  d0 <- d; d0$event[d0$E == 1] <- 0L                       # zero-event example: no external events
  stopifnot(identical(step1_status(d0), "undefined_step1"), identical(step1_status(d), "ok"))

  ## ---- chosen: Cox two-step, code/TAN_method.R ----------------------------------------------------
  cenv <- new.env(parent = globalenv())
  sys.source(file.path(code_dir, "TAN_method.R"), envir = cenv)
  rc <- cenv$TAN_method(d[, c("time", "event", "Z", "E")], c_adj_TAN = 10, rmst_tau = 24, power_eta = 0.975)

  ## ---- independent checks: the two Cox fits written out here ---------------------------------------
  ctl <- d[d$Z == 0, ]
  f1 <- coxph(Surv(time, event) ~ E, data = ctl)
  w_chk <- exp(-10 * abs(unname(coef(f1)["E"])))
  d$w <- ifelse(d$E == 1, w_chk, 1)
  f2 <- coxph(Surv(time, event) ~ Z, data = d, weights = w)               # robust SE (coxph default, non-integer w)
  f2_mb <- coxph(Surv(time, event) ~ Z, data = d, weights = w, robust = FALSE)
  f2_w0 <- coxph(Surv(time, event) ~ Z, data = d[d$E == 0, ])
  f2_w1 <- coxph(Surv(time, event) ~ Z, data = d)
  dev_w    <- abs(unname(rc$w_TAN) - w_chk)
  dev_beta <- abs(unname(rc$estimate_mean) - unname(coef(f2)["Z"]))
  dev_se   <- abs(unname(rc$estimate_se) - sqrt(vcov(f2)["Z", "Z"])) / unname(rc$estimate_se)
  lo <- min(coef(f2_w0)["Z"], coef(f2_w1)["Z"]); hi <- max(coef(f2_w0)["Z"], coef(f2_w1)["Z"])
  b_h <- unname(rc$estimate_mean)
  stopifnot(dev_w < 1e-12, dev_beta < 1e-12, dev_se < 1e-10, b_h >= lo - 1e-12, b_h <= hi + 1e-12,
            identical(unname(rc$decision), unname(rc$z_score) < qnorm(0.025)))

  list(status = "ok",
       summary = sprintf("Cox two-step: |beta_ext| %.3f -> w %.3f, log-HR %.3f (robust se %.3f, model-based se %.3f, z %.2f); hand-written coxph refit agrees (|d beta| %.1e, rel d se %.1e)",
                         -log(w_chk) / 10, w_chk, b_h, unname(rc$estimate_se), sqrt(vcov(f2_mb)["Z", "Z"]),
                         unname(rc$z_score), dev_beta, dev_se),
       numbers = list(n_trt = n_trt, n_ctl = n_ctl, n_ext = n_ext, events = sum(d$event), c_adj = 10, alpha_one_sided = 0.025,
                      beta_ext = unname(coef(f1)["E"]), w_TAN = unname(rc$w_TAN), beta_h = b_h,
                      se_h_robust = unname(rc$estimate_se), se_h_model_based = sqrt(vcov(f2_mb)["Z", "Z"]),
                      z = unname(rc$z_score), reject = unname(rc$decision), rmst_diff_tau24 = unname(rc$est_diff),
                      beta_h_noborrow = unname(coef(f2_w0)["Z"]), beta_h_fullpool = unname(coef(f2_w1)["Z"]),
                      guard_zero_event_example = step1_status(d0),
                      check_w_absdiff = dev_w, check_beta_absdiff = dev_beta, check_se_reldiff = dev_se,
                      true_loghr_conditional = log(0.70), true_external_drift_loghr = log(1.10)))
}, error = function(e) list(status = "failed", summary = "smoke test errored", numbers = list(), error = conditionMessage(e)))
smoke_write(row_id, chosen, pkg, res$status, res$summary, res$numbers, error = res$error)
