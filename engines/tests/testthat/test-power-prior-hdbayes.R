# PP_FIXED 2.0 (binary, continuous) and NPP 2.0 (continuous): hdbayes' regression power priors (glm.pp, lm.npp), the
# default engines, in 35_engine_power_prior_hdbayes.R. Checked here: the patient rows per historical study; the lm.npp
# data with an aliased treatment column; agreement with the closed form where the models coincide (large samples, equal
# sds); per-study a0; with covariates, a0 = 0 against hdbayes' own no-borrowing fit (glm.post) and the reported effects
# against the g-computation of the draws; scale invariance of the continuous fits; the default engines and the refusal of
# 1.x analyses. The fits need hdbayes with its compiled programs, cmdstanr and CmdStan; otherwise they are skipped.

hd_ok <- function() {
  requireNamespace("hdbayes", quietly = TRUE) && requireNamespace("cmdstanr", quietly = TRUE) &&
    !inherits(tryCatch(pp_hdbayes_model(cmdstan_setup("hdbayes"), "glm_pp"), error = function(e) e), "error")
}
no_hd <- "the hdbayes engine needs hdbayes, cmdstanr and CmdStan"
hd_fast <- list(chains = 2, iter = 1500, warmup = 500)
hd_env <- function(method, params = list(), estimand = example_estimand(), rules = list(), version = "2.0", seed = 5)
  list(config = list(config_id = tolower(method), method_id = method, role = "comparator", params = params, label = method),
       estimand = estimand, execution = list(seed = seed, n_draws = 4000, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = version)
# |a - b| within `k` posterior sds of b plus four Monte Carlo standard errors
near <- function(a, b, k = 0.1, label = "") {
  tol <- k * b$sd + 4 * b$sd / sqrt(1000)
  expect_lt(abs(a$mean - b$mean), tol, label = paste(label, "mean"))
}
pl_binary_ds <- function() example_json("synthetic_pscl_imbalanced_v1")

# ---- data (no Stan) ----------------------------------------------------------------------------------------------------
test_that("patient rows per historical study: counts by study; by_study = FALSE is the frame commensurate gets", {
  ds <- example_dataset()
  p1 <- patient_frame(ds, by_study = TRUE)
  d <- p1$data
  expect_equal(names(d), c("y", "trt", "ext", "study"))
  expect_equal(as.vector(table(d$study)), c(90, 100, 80))
  expect_equal(c(sum(d$y[d$study == 1]), sum(d$y[d$study == 2])), c(30, 20))
  expect_true(all(d$ext[d$study > 0] == 1) && all(d$trt[d$study > 0] == 0))
  p0 <- patient_frame(ds)
  expect_equal(names(p0$data), c("y", "trt", "ext"))
  expect_equal(nrow(p0$data), 270); expect_equal(sum(p0$data$y[p0$data$ext == 1]), 50)
  cds <- cont_dataset()
  pc <- patient_frame(cds, by_study = TRUE)$data
  expect_equal(as.vector(tapply(pc$y[pc$study > 0], pc$study[pc$study > 0], mean)), c(10, 11))
  expect_equal(as.vector(tapply(pc$y[pc$study > 0], pc$study[pc$study > 0], sd)), c(4, 5))
  expect_false("study" %in% names(patient_frame(cds)$data))
})

test_that("records without a study column cannot give two historical studies their own a0: summary rows, with a warning", {
  ds <- pl_binary_ds()
  ds$historical <- list(list(study_id = "A", arm = "control", n = 100, x = 40), list(study_id = "B", arm = "control", n = 200, x = 92))
  ds$participant_level$columns$study <- NULL           # records that do not say which study an external control is from
  pf <- patient_frame(ds, by_study = TRUE)
  expect_equal(pf$source, "summary")
  expect_match(pf$warnings, "no study column")
  expect_equal(as.vector(table(pf$data$study)), c(150, 100, 200))
  expect_equal(patient_frame(ds)$source, "participant_level")        # pooled history: the records are fine
  # with one common a0 the external controls form one data set, so the records and their covariates are used
  dd <- pp_hdbayes_data(ds, TRUE, FALSE, "PP_FIXED")
  expect_equal(dd$frame$source, "participant_level"); expect_length(dd$data.list, 2)
})

test_that("lm.npp data with the treatment column zero in the history: no NA, and the normal equations hold", {
  dd <- pp_hdbayes_data(cont_dataset(), TRUE, TRUE, "NPP")
  sd <- npp_lm_standat(dd$formula, dd$data.list, c(0, 0), c(10, 10), 1, 1)
  expect_false(anyNA(sd$hist_mle))
  for (k in 1:2) {
    X0 <- model.matrix(dd$formula, dd$data.list[[k + 1]]); y0 <- dd$data.list[[k + 1]]$y
    expect_equal(drop(sd$hist_prec[k, , ] %*% sd$hist_mle[, k]), drop(crossprod(X0, y0)), tolerance = 1e-10, ignore_attr = TRUE)
  }
  one <- npp_lm_standat(dd$formula, dd$data.list[1:2], c(0, 0), c(10, 10), 1, 1)
  expect_equal(dim(one$n0s), 1L); expect_equal(dim(one$a0_upper), 1L)    # written as arrays, not scalars
})

test_that("settings and default engines", {
  expect_equal(pp_hdbayes_a0(0.3, 3), rep(0.3, 3))
  expect_error(pp_hdbayes_a0(c(0.3, 0.2), 3), "one value per historical study")
  expect_error(pp_hdbayes_a0(1.2, 1), "a0 must lie in")
  expect_error(pp_hdbayes_mcmc(list(iter = 100, warmup = 100)), "iter > warmup")
  expect_equal(pp_default_engine("PP_FIXED", example_dataset()), "hdbayes")
  expect_equal(pp_default_engine("PP_FIXED", cont_dataset()), "hdbayes")
  expect_equal(pp_default_engine("NPP", cont_dataset()), "hdbayes")
  expect_equal(pp_default_engine("NPP", example_dataset()), "quadrature")
  expect_error(engine_npp_hdbayes(example_dataset(), list(), example_estimand(), example_execution()), "binary NPP runs engine 'quadrature'")
})

test_that("1.x PP_FIXED (binary, continuous) and continuous NPP 1.x analyses are refused; binary NPP 1.3 is not", {
  for (v in c("1.2", "1.0")) {
    r <- run_configuration(hd_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), version = v), example_dataset())
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("PP_FIXED %s analysis was made before PP_FIXED 2.0.*commit cbc8de3", v))
    r <- run_configuration(hd_env("NPP", list(engine = "quadrature"), cont_estimand(), version = v), cont_dataset())
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("continuous NPP %s analysis was made before NPP 2.0", v))
  }
  expect_equal(run_configuration(hd_env("NPP", list(), version = "1.3"), example_dataset())$status, "ok")
  r <- run_configuration(hd_env("NPP", list(), version = "1.3"), example_dataset())
  expect_equal(r$engine$name, "quadrature")
})

# ---- fits -------------------------------------------------------------------------------------------------------------
test_that("binary, no covariates: agrees with the closed form in large samples (per-study a0 too); default engine is hdbayes", {
  skip_if_not(hd_ok(), no_hd)
  big <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 2000, x = 600), list(study_id = "H2", arm = "control", n = 1500, x = 540)),
                         xc = 120, nc = 400, xt = 200, nt = 400)
  for (a0 in list(0.5, c(0.2, 0.8))) {
    r <- run_configuration(hd_env("PP_FIXED", list(a0 = a0, mcmc = list(chains = 4, iter = 2000, warmup = 500))), big)
    ref <- run_configuration(hd_env("PP_FIXED", list(a0 = a0, engine = "analytic")), big)
    expect_equal(r$status, "ok"); expect_equal(r$engine$name, "hdbayes")
    for (q in c("p_control", "p_treatment", "risk_difference")) {
      near(r$estimates[[q]], ref$estimates[[q]], label = paste(q, paste(a0, collapse = "/")))
      expect_lt(abs(r$estimates[[q]]$sd / ref$estimates[[q]]$sd - 1), 0.06, label = paste(q, "sd"))
    }
    cd <- r$borrowing$conflict_diagnostics
    expect_equal(cd$historical_studies_fitted, if (length(a0) > 1) "one data set per study, each with its own a0" else "external controls as one data set (one common a0)")
    expect_equal(r$borrowing$prior_ess[[1]]$value, sum(rep_len(a0, 2) * c(2000, 1500)))
    expect_equal(r$borrowing$prior_ess[[1]]$definition, "a0_weighted_external_n")
    expect_null(r$borrowing$comparison)
    expect_equal(r$provenance$n_draws, 4L * 1500L)
    expect_true(is.finite(r$provenance$mc_se_mean_risk_difference))
  }
})

test_that("a study with a0 = 0 is the same fit as leaving it out", {
  skip_if_not(hd_ok(), no_hd)
  ds <- example_dataset()
  a <- engine_pp_fixed_hdbayes(ds, list(a0 = c(0, 0.6), mcmc = hd_fast), example_estimand(), example_execution(9))
  b <- engine_pp_fixed_hdbayes(example_dataset(hist = ds$historical[2]), list(a0 = 0.6, mcmc = hd_fast), example_estimand(), example_execution(9))
  for (q in names(a$estimates)) near(a$estimates[[q]], b$estimates[[q]], k = 0.05, label = q)
})

test_that("with covariates, a study with a0 = 0 is the same fit as leaving it out, also when its covariates are shifted", {
  # the example's external controls split into two studies, the second with x1 + 3 and x2 + 2: the covariates are
  # centred and scaled over the current trial and the studies with a0 > 0, so EXT2 at a0 = 0 changes nothing
  ds <- pl_binary_ds()
  rec <- read_records_csv(participant_level_file(ds))
  h <- which(rec$source == "historical")
  two <- h[seq(2, length(h), by = 2)]
  rec$study[two] <- "EXT2"; rec$x1[two] <- rec$x1[two] + 3; rec$x2[two] <- rec$x2[two] + 2
  f <- tempfile(fileext = ".csv"); utils::write.csv(rec, f, row.names = FALSE)
  cnt <- function(id) list(study_id = id, arm = "control", n = sum(rec$study == id), x = sum(rec$outcome[rec$study == id]))
  ds2 <- ds; ds2$participant_level$path <- f; ds2$historical <- list(cnt("EXT1"), cnt("EXT2"))
  ds1 <- ds2; ds1$historical <- ds2$historical[1]
  rec1 <- rec[rec$study != "EXT2", ]; f1 <- tempfile(fileext = ".csv"); utils::write.csv(rec1, f1, row.names = FALSE)
  ds1$participant_level$path <- f1
  # the standardisation (no Stan): EXT2 left out of it at a0 = 0, in it at a0 > 0
  d2 <- pp_hdbayes_data(ds2, TRUE, TRUE, "PP_FIXED", c(0.6, 0))
  d1 <- pp_hdbayes_data(ds1, TRUE, FALSE, "PP_FIXED", 0.6)
  expect_equal(d2$cov_mean, d1$cov_mean); expect_equal(d2$cov_sd, d1$cov_sd)
  expect_false(isTRUE(all.equal(pp_hdbayes_data(ds2, TRUE, TRUE, "PP_FIXED", c(0.6, 0.3))$cov_mean, d1$cov_mean)))
  expect_equal(pp_hdbayes_data(ds2, TRUE, TRUE, "NPP")$cov_mean, colMeans(as.matrix(patient_frame(ds2, TRUE, TRUE)$data[d1$frame$covariates])))
  skip_if_not(hd_ok(), no_hd)
  ex <- example_execution(21)
  mc <- list(chains = 4, iter = 2000, warmup = 500)
  a <- engine_pp_fixed_hdbayes(ds2, list(a0 = c(0.6, 0), mcmc = mc), example_estimand(), ex)
  b <- engine_pp_fixed_hdbayes(ds1, list(a0 = 0.6, mcmc = mc), example_estimand(), ex)
  expect_equal(a$borrowing$conflict_diagnostics$patient_data, "participant_level")
  for (q in names(a$estimates)) near(a$estimates[[q]], b$estimates[[q]], k = 0.05, label = paste("a0 = 0 vs left out", q))
  expect_equal(a$borrowing$prior_ess[[1]]$value, b$borrowing$prior_ess[[1]]$value)
})

test_that("binary with covariates: a0 = 0 equals hdbayes' glm.post on the current trial; RD is the g-computation of the draws", {
  skip_if_not(hd_ok(), no_hd)
  ds <- pl_binary_ds()
  ex <- example_execution(13)
  f <- pp_hdbayes_fit(ds, list(a0 = 0, mcmc = list(chains = 4, iter = 2000, warmup = 500)), example_estimand(), ex, "pp")
  s <- pp_hdbayes_summary(f, ds, example_estimand(), ex)
  # the g-computation by hand from the draws and the standardised covariates of the 150 current-trial participants
  Z <- f$data$Zcur
  expect_equal(nrow(Z), 150)
  pc <- vapply(seq_along(f$draws$alpha), function(i) mean(plogis(f$draws$alpha[i] + Z %*% f$draws$G[i, ])), numeric(1))
  pt <- vapply(seq_along(f$draws$alpha), function(i) mean(plogis(f$draws$alpha[i] + f$draws$beta[i] + Z %*% f$draws$G[i, ])), numeric(1))
  expect_equal(s$estimates$p_control$mean, mean(pc), tolerance = 1e-12)
  expect_equal(s$estimates$risk_difference$mean, mean(pt - pc), tolerance = 1e-12)
  # hdbayes' own no-borrowing fit on the same rows and priors
  dd <- f$data
  post <- suppressMessages(hdbayes::glm.post(dd$formula, stats::binomial("logit"), dd$data.list[1], beta.mean = 0, beta.sd = 10,
                                             chains = 4, iter_warmup = 500, iter_sampling = 1500, refresh = 0, show_messages = FALSE, seed = 3))
  G <- as.matrix(as.data.frame(post)[, f$data$frame$covariates])
  g <- gcomp_draws(post[["(Intercept)"]], post[["trt"]], G, Z, "logit")
  for (q in c("p_control", "risk_difference")) {
    ref <- list(mean = mean(g[[if (q == "p_control") "control" else "difference"]]), sd = sd(g[[if (q == "p_control") "control" else "difference"]]))
    near(s$estimates[[q]], ref, label = paste("a0 = 0 vs glm.post", q))
    expect_lt(abs(s$estimates[[q]]$sd / ref$sd - 1), 0.08, label = paste(q, "sd"))
  }
  expect_match(s$borrowing$prior_description, "not the same model as NO_BORROW at a0 = 0 or FULL_POOL at a0 = 1")
  expect_equal(vapply(s$borrowing$conflict_diagnostics$covariates, `[[`, "", "name"), c("x1", "x2", "x3", "x4"))
  # adjust = false: the summary data, no covariates, and no anchor sentence
  r0 <- engine_pp_fixed_hdbayes(ds, list(a0 = 0.5, adjust = FALSE, mcmc = hd_fast), example_estimand(), ex)
  expect_equal(r0$borrowing$conflict_diagnostics$patient_data, "summary")
  expect_no_match(r0$borrowing$prior_description, "NO_BORROW")
})

test_that("continuous, equal sds: PP_FIXED agrees with the closed form (arm sds known) in large samples", {
  skip_if_not(hd_ok(), no_hd)
  ds <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 600, mean = 10.2, sd = 4.2), list(study_id = "H2", arm = "control", n = 400, mean = 10.8, sd = 4.2)),
                     trt = list(n = 300, mean = 12.5, sd = 4.2), ctl = list(n = 300, mean = 10.4, sd = 4.2))
  for (a0 in list(0.5, c(0.1, 0.9))) {
    r <- run_configuration(cont_env("PP_FIXED", list(a0 = a0, mcmc = list(chains = 4, iter = 2000, warmup = 500))), ds)
    ref <- run_configuration(cont_env("PP_FIXED", list(a0 = a0, engine = "analytic")), ds)
    expect_equal(r$engine$name, "hdbayes")
    for (q in c("mean_control", "mean_treatment", "mean_difference")) {
      near(r$estimates[[q]], ref$estimates[[q]], label = q)
      expect_lt(abs(r$estimates[[q]]$sd / ref$estimates[[q]]$sd - 1), 0.06, label = paste(q, "sd"))
    }
    expect_lt(abs(r$borrowing$conflict_diagnostics$outcome_sd_posterior_median / 4.2 - 1), 0.03)
  }
})

test_that("continuous fits are scale invariant: outcome x 10 gives every summary x 10", {
  skip_if_not(hd_ok(), no_hd)
  ds <- cont_dataset(); big <- ds
  sc <- function(a) { a$mean <- 10 * a$mean; a$sd <- 10 * a$sd; a }
  big$current$control <- sc(ds$current$control); big$current$treatment <- sc(ds$current$treatment); big$historical <- lapply(ds$historical, sc)
  e1 <- cont_estimand(c_sd = 420); e10 <- cont_estimand(c_sd = 4200)
  for (m in c("PP_FIXED", "NPP")) {
    p <- list(mcmc = hd_fast); if (m == "PP_FIXED") p$a0 <- c(0.3, 0.7)
    a <- run_configuration(cont_env(m, p, estimand = e1), ds)
    b <- run_configuration(cont_env(m, p, estimand = e10), big)
    for (q in names(a$estimates)) {
      expect_equal(b$estimates[[q]]$mean, 10 * a$estimates[[q]]$mean, tolerance = 1e-6, label = paste(m, q))
      expect_equal(b$estimates[[q]]$sd, 10 * a$estimates[[q]]$sd, tolerance = 1e-6, label = paste(m, q, "sd"))
    }
    if (m == "NPP") expect_equal(b$borrowing$weight$value, a$borrowing$weight$value, tolerance = 1e-6)
  }
})

test_that("continuous with covariates: the mean difference is the treatment coefficient, the control mean the intercept plus the slopes at the current covariate means", {
  skip_if_not(hd_ok(), no_hd)
  ds <- example_json("synthetic_pscl_continuous_imbalanced_v1")
  est <- cont_estimand(c_sd = 659)
  for (model in c("pp", "npp")) {
    p <- list(mcmc = hd_fast); if (model == "pp") p$a0 <- 0.5
    f <- pp_hdbayes_fit(ds, p, est, example_execution(4), model)
    s <- pp_hdbayes_summary(f, ds, est, example_execution(4))
    sr <- f$data$s
    expect_equal(sr, ds$current$control$sd)
    expect_equal(s$estimates$mean_difference$mean, mean(f$draws$beta) * sr, tolerance = 1e-12)
    expect_equal(s$estimates$mean_control$mean, mean(f$draws$alpha + f$draws$G %*% colMeans(f$data$Zcur)) * sr, tolerance = 1e-12)
    expect_equal(s$borrowing$conflict_diagnostics$patient_data, "participant_level")
    expect_equal(s$borrowing$conflict_diagnostics$divergent_transitions, 0L)
  }
})

test_that("continuous NPP: a0 per study falls under conflict and when the sample sds disagree; Beta priors at the ends approach PP_FIXED a0 = 0 / 1", {
  skip_if_not(hd_ok(), no_hd)
  conc <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, mean = 10.6, sd = 4.2)))
  conf <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, mean = 15, sd = 4.2)))
  sdis <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, mean = 10.6, sd = 9)))
  w <- function(d, p = list()) run_configuration(cont_env("NPP", c(p, list(mcmc = hd_fast))), d)
  a_conc <- w(conc); a_conf <- w(conf); a_sdis <- w(sdis)
  expect_equal(a_conc$engine$name, "hdbayes")
  expect_gt(a_conc$borrowing$weight$value, 0.4)
  expect_lt(a_conf$borrowing$weight$value, 0.1)
  expect_lt(a_sdis$borrowing$weight$value, 0.1)        # shared variance: a0 reacts to the sds too (the quadrature engine does not)
  q <- run_configuration(cont_env("NPP", list(engine = "quadrature")), sdis)
  expect_gt(q$borrowing$weight$value, 0.3)
  hi <- w(conc, list(a0_prior = list(dist = "beta", a = 2000, b = 1)))
  lo <- w(conc, list(a0_prior = list(dist = "beta", a = 1, b = 2000)))
  p1 <- run_configuration(cont_env("PP_FIXED", list(a0 = 1, mcmc = hd_fast)), conc)
  p0 <- run_configuration(cont_env("PP_FIXED", list(a0 = 0, mcmc = hd_fast)), conc)
  near(hi$estimates$mean_control, p1$estimates$mean_control, k = 0.15, label = "Beta(2000, 1) vs a0 = 1")
  near(lo$estimates$mean_control, p0$estimates$mean_control, k = 0.15, label = "Beta(1, 2000) vs a0 = 0")
  cd <- a_conc$borrowing$conflict_diagnostics
  expect_named(cd$a0_posterior_mean_by_study, "H1")
  expect_equal(a_conc$borrowing$prior_ess[[1]]$value, 150 * cd$a0_posterior_mean_by_study$H1)
})
