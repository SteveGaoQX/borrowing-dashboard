source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B9 — Tan et al. (2022) frequentist two-step hybrid control arm. Smoke test, round 1 (2026-10-19).
#
# The authors released no code, so both candidates are IN-HOUSE files copied into ./code (see code/SOURCE.md):
#   chosen : tan_exp_twostep() from code/run_M6_TAN.R (MDS-1 reference; exponential model in both steps, closed-form MLE,
#            which is the model the paper used for its Section 3 simulations)
#   second : TAN_method() from code/TAN_method.R (Cox model in both steps, the paper-named alternative; RWD_survival project)
# Only the function definitions are taken from run_M6_TAN.R (its driver reads MDS-1 files and is not executed here).
#
# Data: simulated here. 150 treated + 75 concurrent controls + 150 external controls, covariates X1 (normal), X2 (binary),
# X3 (normal), exponential event times, administrative censoring at uniform(24, 48) months of follow-up. External
# controls have a hazard multiplier of 1.10 (mild drift) and a shifted X1 distribution. Covariates are generated but, as in
# the paper (Section 2.2), the two-step models do not adjust for them: covariate balance is a prerequisite, not part of
# the method.
row_id <- "B9"; chosen <- "tan_exp_twostep (in-house, MDS-1 reference run_M6_TAN.R)"; pkg <- "survival"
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

  ## ---- chosen: exponential closed form, functions only from code/run_M6_TAN.R -------------------
  ex <- parse(file.path(code_dir, "run_M6_TAN.R"), keep.source = FALSE)
  keep <- c("C_ADJ_TAN", "ALPHA_ONE_SIDED", "RMST_TAU", "Z_CRIT", "Z_CI", "TAN_COLS", "tan_empty", "rmst_exp",
            "tan_input", "tan_exp_twostep")
  env <- new.env(parent = globalenv())
  env$N_EXT <- n_ext; env$N_CTL <- n_ctl; env$N_TRT <- n_trt      # the function asserts the arm sizes
  n_eval <- 0L
  for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% keep) { eval(e, env); n_eval <- n_eval + 1L }
  stopifnot(n_eval == length(keep))
  r <- env$tan_exp_twostep(env$tan_input(d), c_adj = 10, alpha = 0.025, tau = 24)
  stopifnot(identical(r$status, "ok"))

  ## ---- independent checks: same exponential model fitted numerically ------------------------------
  ctl <- d[d$Z == 0, ]
  g1 <- glm(event ~ E + offset(log(time)), family = poisson, data = ctl)
  wt <- ifelse(d$E == 1, r$w_TAN, 1)
  g2 <- suppressWarnings(glm(event ~ Z + offset(log(time)), family = poisson, data = d, weights = wt))
  g2_w0 <- glm(event ~ Z + offset(log(time)), family = poisson, data = d[d$E == 0, ])
  g2_w1 <- glm(event ~ Z + offset(log(time)), family = poisson, data = d)
  dev_step1 <- abs(unname(coef(g1)["E"]) - r$beta_ext)
  dev_beta  <- abs(unname(coef(g2)["Z"]) - r$beta_h)
  dev_se    <- abs(unname(sqrt(vcov(g2)["Z", "Z"])) - r$se_h) / r$se_h
  lo <- min(coef(g2_w0)["Z"], coef(g2_w1)["Z"]); hi <- max(coef(g2_w0)["Z"], coef(g2_w1)["Z"])
  stopifnot(dev_step1 < 1e-6, dev_beta < 1e-6, dev_se < 1e-5,
            abs(r$w_TAN - exp(-10 * abs(r$beta_ext))) < 1e-12,
            r$beta_h >= lo - 1e-12, r$beta_h <= hi + 1e-12)

  ## ---- second candidate: Cox two-step (code/TAN_method.R) ----------------------------------------
  cenv <- new.env(parent = globalenv())
  sys.source(file.path(code_dir, "TAN_method.R"), envir = cenv)
  rc <- cenv$TAN_method(d[, c("time", "event", "Z", "E")], c_adj_TAN = 10, rmst_tau = 24, power_eta = 0.975)

  list(status = "ok",
       summary = sprintf("exp two-step: beta_ext %.3f -> w %.3f, log-HR %.3f (se %.3f, z %.2f); glm-Poisson refit agrees (|d beta| %.1e, rel d se %.1e); Cox two-step log-HR %.3f (w %.3f)",
                         r$beta_ext, r$w_TAN, r$beta_h, r$se_h, r$z_score, dev_beta, dev_se,
                         unname(rc$estimate_mean), unname(rc$w_TAN)),
       numbers = list(n_trt = n_trt, n_ctl = n_ctl, n_ext = n_ext, events = sum(d$event), c_adj = 10, alpha_one_sided = 0.025,
                      beta_ext = r$beta_ext, w_TAN = r$w_TAN, beta_h = r$beta_h, se_h = r$se_h, z = r$z_score,
                      reject = r$reject, rmst_diff_tau24 = r$rmst_diff, eff_ext_events = r$eff_ext_events,
                      beta_h_noborrow = unname(coef(g2_w0)["Z"]), beta_h_fullpool = unname(coef(g2_w1)["Z"]),
                      check_glm_step1_absdiff = dev_step1, check_glm_beta_absdiff = dev_beta, check_glm_se_reldiff = dev_se,
                      cox_abs_beta_ext = unname(-log(rc$w_TAN) / 10), cox_w_TAN = unname(rc$w_TAN),
                      cox_beta_h = unname(rc$estimate_mean), cox_se_h = unname(rc$estimate_se), cox_reject = unname(rc$decision),
                      true_loghr_conditional = log(0.70), true_external_drift_loghr = log(1.10)))
}, error = function(e) list(status = "failed", summary = "smoke test errored", numbers = list(), error = conditionMessage(e)))
smoke_write(row_id, chosen, pkg, res$status, res$summary, res$numbers, error = res$error)
