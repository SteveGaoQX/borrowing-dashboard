# PP_FIXED 3.0 (binary, continuous) and NPP 3.0 (binary, continuous): hdbayes' regression power priors (glm.pp, glm.npp,
# lm.npp), the default engines, in 35_engine_power_prior_hdbayes.R. Checked here: the patient rows per historical study; the lm.npp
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
hd_env <- function(method, params = list(), estimand = example_estimand(), rules = list(), version = "3.0", seed = 5)
  list(config = list(config_id = tolower(method), method_id = method, role = "comparator", params = params, label = method),
       estimand = estimand, execution = list(seed = seed, n_draws = 4000, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = version)
# |a - b| within `k` posterior sds of b plus four Monte Carlo standard errors
near <- function(a, b, k = 0.1, label = "") {
  tol <- k * b$sd + 4 * b$sd / sqrt(1000)
  expect_lt(abs(a$mean - b$mean), tol, label = paste(label, "mean"))
}
pl_binary_ds <- function() example_json("synthetic_pscl_imbalanced_v1")
# hdbayes is fitted to participant-level records: the summary fixtures as records that reproduce them (helper-records.R)
rec_binary <- function(...) as_records(example_dataset(...))
rec_cont <- function(...) as_records(cont_dataset(...))

# ---- data (no Stan) ----------------------------------------------------------------------------------------------------
test_that("patient rows per historical study: counts by study; by_study = FALSE is the frame commensurate gets", {
  ds <- rec_binary()
  p1 <- patient_frame(ds, by_study = TRUE)
  d <- p1$data
  expect_equal(names(d), c("y", "trt", "ext", "study"))
  expect_equal(as.vector(table(d$study)), c(90, 100, 80))
  expect_equal(c(sum(d$y[d$study == 1]), sum(d$y[d$study == 2])), c(30, 20))
  expect_true(all(d$ext[d$study > 0] == 1) && all(d$trt[d$study > 0] == 0))
  p0 <- patient_frame(ds)
  expect_equal(names(p0$data), c("y", "trt", "ext"))
  expect_equal(nrow(p0$data), 270); expect_equal(sum(p0$data$y[p0$data$ext == 1]), 50)
  cds <- rec_cont()
  pc <- patient_frame(cds, by_study = TRUE)$data
  expect_equal(as.vector(tapply(pc$y[pc$study > 0], pc$study[pc$study > 0], mean)), c(10, 11))
  expect_equal(as.vector(tapply(pc$y[pc$study > 0], pc$study[pc$study > 0], sd)), c(4, 5))
  expect_false("study" %in% names(patient_frame(cds)$data))
})

test_that("records without a study column cannot give two historical studies their own a0: the summaries are used", {
  ds <- pl_binary_ds()
  ds$historical <- list(list(study_id = "A", arm = "control", n = 100, x = 40), list(study_id = "B", arm = "control", n = 200, x = 92))
  ds$participant_level$columns$study <- NULL           # records that do not say which study an external control is from
  expect_error(patient_frame(ds, by_study = TRUE), "no study column")
  expect_equal(route_engine("NPP", ds), "quadrature"); expect_equal(route_engine("PP_FIXED", ds, list(a0 = c(0.3, 0.6))), "analytic")
  expect_match(route_calculation("NPP", ds, list(), "quadrature")$records_not_used, "no study column")
  expect_equal(route_engine("PP_FIXED", ds, list(a0 = 0.5)), "hdbayes")   # one common a0: the records are fine
  expect_equal(patient_frame(ds)$source, "participant_level")        # pooled history: the records are fine
  # with one common a0 the external controls form one data set, so the records and their covariates are used
  dd <- pp_hdbayes_data(ds, TRUE, FALSE, "PP_FIXED")
  expect_equal(dd$frame$source, "participant_level"); expect_length(dd$data.list, 2)
})

test_that("lm.npp data with the treatment column zero in the history: no NA, and the normal equations hold", {
  dd <- pp_hdbayes_data(rec_cont(), TRUE, TRUE, "NPP")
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
  for (m in c("PP_FIXED", "NPP", "NO_BORROW", "FULL_POOL")) {           # records: hdbayes; summaries: the direct calculation
    expect_equal(route_engine(m, rec_binary()), "hdbayes"); expect_equal(route_engine(m, rec_cont()), "hdbayes")
    direct <- if (m == "NPP") "quadrature" else "analytic"
    expect_equal(route_engine(m, example_dataset()), direct); expect_equal(route_engine(m, cont_dataset()), direct)
  }
  expect_error(patient_frame(example_dataset(), who = "PP_FIXED (engine hdbayes)"), "summary data only")
  expect_equal(pp_hdbayes_beta_prior(rec_binary(), example_estimand(), 3, 1), list(mean = c(0, 0, 0), sd = c(1.8, 10, 10)))
  expect_error(npp_a0_grid(list(a0_grid = c(0, 0.5))), "at least 3 values")
})

test_that("saved analyses whose numbers would change are refused: PP_FIXED 1.x, binary PP_FIXED 2.x, continuous NPP 1.x, binary NPP 1.x / 2.x on its default engine", {
  for (v in c("1.2", "1.0")) {
    r <- run_configuration(hd_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), version = v), rec_binary())
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("PP_FIXED %s analysis was made before PP_FIXED 2.0.*commit cbc8de3", v))
    r <- run_configuration(hd_env("NPP", list(engine = "quadrature"), cont_estimand(), version = v), rec_cont())
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("continuous NPP %s analysis was made before NPP 2.0", v))
  }
  r <- run_configuration(hd_env("PP_FIXED", list(a0 = 0.5), version = "2.0"), rec_binary())
  expect_equal(r$status, "failed"); expect_match(r$error, "binary PP_FIXED 2.0 analysis was made before PP_FIXED 3.0.*N\\(0, 1.8\\^2\\).*commit 64e257f9")
  expect_equal(run_configuration(hd_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), version = "2.0"), rec_binary())$status, "ok")   # unchanged
  for (v in c("1.3", "2.0")) {
    r <- run_configuration(hd_env("NPP", list(), version = v), rec_binary())
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("binary NPP %s analysis was made before NPP 3.0.*name engine quadrature", v))
    r <- run_configuration(hd_env("NPP", list(engine = "quadrature"), version = v), rec_binary())   # the engine it ran, named: unchanged
    expect_equal(r$status, "ok"); expect_equal(r$engine$name, "quadrature")
  }
  # continuous PP_FIXED 2.0 is unchanged in 3.0
  expect_equal(run_configuration(hd_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), cont_estimand(), version = "2.0"), rec_cont())$status, "ok")
})

# ---- fits -------------------------------------------------------------------------------------------------------------
test_that("binary, no covariates: agrees with the closed form in large samples (per-study a0 too); default engine is hdbayes", {
  skip_if_not(hd_ok(), no_hd)
  big <- rec_binary(hist = list(list(study_id = "H1", arm = "control", n = 2000, x = 600), list(study_id = "H2", arm = "control", n = 1500, x = 540)),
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
  ds <- rec_binary()
  a <- engine_pp_fixed_hdbayes(ds, list(a0 = c(0, 0.6), mcmc = hd_fast), example_estimand(), example_execution(9))
  b <- engine_pp_fixed_hdbayes(rec_binary(hist = ds$historical[2]), list(a0 = 0.6, mcmc = hd_fast), example_estimand(), example_execution(9))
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
  post <- suppressMessages(hdbayes::glm.post(dd$formula, stats::binomial("logit"), dd$data.list[1], beta.mean = 0, beta.sd = c(1.8, rep(10, 5)),
                                             chains = 4, iter_warmup = 500, iter_sampling = 1500, refresh = 0, show_messages = FALSE, seed = 3))
  G <- as.matrix(as.data.frame(post)[, f$data$frame$covariates])
  g <- gcomp_draws(post[["(Intercept)"]], post[["trt"]], G, Z, "logit")
  for (q in c("p_control", "risk_difference")) {
    ref <- list(mean = mean(g[[if (q == "p_control") "control" else "difference"]]), sd = sd(g[[if (q == "p_control") "control" else "difference"]]))
    near(s$estimates[[q]], ref, label = paste("a0 = 0 vs glm.post", q))
    expect_lt(abs(s$estimates[[q]]$sd / ref$sd - 1), 0.08, label = paste(q, "sd"))
  }
  expect_equal(vapply(s$borrowing$conflict_diagnostics$covariates, `[[`, "", "name"), c("x1", "x2", "x3", "x4"))
  # NO_BORROW 2.0 is this glm.post fit (the engine's "post" model on the current rows): the same numbers
  nb <- engine_no_borrow_hdbayes(ds, list(mcmc = list(chains = 4, iter = 2000, warmup = 500)), example_estimand(), ex)
  expect_equal(nb$engine$name, "hdbayes"); expect_equal(nb$borrowing$prior_ess[[1]]$value, 0)
  expect_equal(vapply(nb$borrowing$conflict_diagnostics$covariates, `[[`, "", "name"), c("x1", "x2", "x3", "x4"))
  for (q in c("p_control", "risk_difference")) {
    ref <- list(mean = mean(g[[if (q == "p_control") "control" else "difference"]]), sd = sd(g[[if (q == "p_control") "control" else "difference"]]))
    near(nb$estimates[[q]], ref, label = paste("NO_BORROW vs glm.post", q))
  }
  # adjust = false: the same records, no covariates
  r0 <- engine_pp_fixed_hdbayes(ds, list(a0 = 0.5, adjust = FALSE, mcmc = hd_fast), example_estimand(), ex)
  expect_equal(r0$borrowing$conflict_diagnostics$patient_data, "participant_level")
})

test_that("anchors on hdbayes: NO_BORROW = glm.post (also with no history), FULL_POOL = PP_FIXED at a0 = 1; the runner routes and refuses", {
  skip_if_not(hd_ok(), no_hd)
  ex <- example_execution(21, n_draws = 8000)
  env <- function(m, params = list(), v = "2.0", est = example_estimand())
    list(config = list(config_id = tolower(m), method_id = m, params = params), estimand = est, execution = ex,
         decision_rules = list(), method_version = v, data_hash = "x", config_hash = "y")
  ds <- pl_binary_ds()
  # no historical data at all: NO_BORROW still runs (the current rows only); FULL_POOL needs a historical study
  bare <- rec_binary(hist = list())
  nb0 <- run_configuration(env("NO_BORROW", list(mcmc = hd_fast)), bare)
  expect_equal(nb0$status, "ok"); expect_equal(nb0$engine$name, "hdbayes"); expect_equal(nb0$borrowing$weight$value, 0)
  # a beta(1, 1)-like intercept prior: near the closed form Beta(1 + 9, 1 + 21) for the control rate
  expect_lt(abs(nb0$estimates$p_control$mean - 10 / 32), 0.02)
  fp0 <- run_configuration(env("FULL_POOL", list(mcmc = hd_fast)), bare)
  expect_equal(fp0$status, "failed")
  # FULL_POOL equals PP_FIXED at a0 = 1, NO_BORROW PP_FIXED at a0 = 0 (same model, same covariates)
  for (m in c("NO_BORROW", "FULL_POOL")) {
    a <- run_configuration(env(m, list(mcmc = hd_fast)), ds)
    b <- run_configuration(env("PP_FIXED", list(a0 = if (m == "NO_BORROW") 0 else 1, mcmc = hd_fast), "3.0"), ds)
    expect_equal(a$status, "ok"); expect_equal(a$engine$name, "hdbayes")
    for (q in names(a$estimates)) near(a$estimates[[q]], b$estimates[[q]], k = 0.05, label = paste(m, "vs PP_FIXED", q))
    expect_equal(a$borrowing$prior_ess[[1]]$value, b$borrowing$prior_ess[[1]]$value)
    expect_equal(vapply(a$borrowing$conflict_diagnostics$covariates, `[[`, "", "name"), c("x1", "x2", "x3", "x4"))
  }
  # adjust = false: the same records without covariates; engine analytic: the closed form as before
  na <- run_configuration(env("NO_BORROW", list(adjust = FALSE, mcmc = hd_fast)), ds)
  expect_equal(na$borrowing$conflict_diagnostics$patient_data, "participant_level")
  cf <- run_configuration(env("FULL_POOL", list(engine = "analytic")), ds)
  expect_equal(cf$engine$name, "analytic"); expect_match(cf$borrowing$prior_description, "^control prior Beta")
  # FULL_POOL takes no a0; a saved 1.x anchor analysis that names no engine is refused, one that names analytic runs
  expect_equal(run_configuration(env("FULL_POOL", list(a0 = 0.5)), ds)$status, "failed")
  old <- run_configuration(env("NO_BORROW", list(), "1.2"), ds)
  expect_equal(old$status, "failed"); expect_match(old$error, "before NO_BORROW 2.0.*64e257f9")
  expect_equal(run_configuration(env("NO_BORROW", list(engine = "analytic"), "1.2"), ds)$status, "ok")
  # continuous: NO_BORROW on hdbayes, FULL_POOL = PP_FIXED at a0 = 1
  cd <- rec_cont(); ce <- cont_estimand()
  cn <- run_configuration(env("NO_BORROW", list(mcmc = hd_fast), est = ce), cd)
  expect_equal(cn$status, "ok"); expect_equal(cn$engine$name, "hdbayes")
  expect_lt(abs(cn$estimates$mean_control$mean - 10.4), 3 * cn$estimates$mean_control$sd)
  cf1 <- run_configuration(env("FULL_POOL", list(mcmc = hd_fast), est = ce), cd)
  cp1 <- run_configuration(env("PP_FIXED", list(a0 = 1, mcmc = hd_fast), "3.0", est = ce), cd)
  for (q in names(cf1$estimates)) near(cf1$estimates[[q]], cp1$estimates[[q]], k = 0.05, label = paste("continuous FULL_POOL", q))
})

test_that("continuous, equal sds: PP_FIXED agrees with the closed form (arm sds known) in large samples", {
  skip_if_not(hd_ok(), no_hd)
  ds <- rec_cont(hist = list(list(study_id = "H1", arm = "control", n = 600, mean = 10.2, sd = 4.2), list(study_id = "H2", arm = "control", n = 400, mean = 10.8, sd = 4.2)),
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
  base <- cont_dataset(); big <- base
  sc <- function(a) { a$mean <- 10 * a$mean; a$sd <- 10 * a$sd; a }
  big$current$control <- sc(base$current$control); big$current$treatment <- sc(base$current$treatment); big$historical <- lapply(base$historical, sc)
  ds <- rec_cont(); big <- as_records(big)                    # the records x 10 as well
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
  conc <- rec_cont(hist = list(list(study_id = "H1", arm = "control", n = 150, mean = 10.6, sd = 4.2)))
  conf <- rec_cont(hist = list(list(study_id = "H1", arm = "control", n = 150, mean = 15, sd = 4.2)))
  sdis <- rec_cont(hist = list(list(study_id = "H1", arm = "control", n = 150, mean = 10.6, sd = 9)))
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


# ---- binary intercept prior and binary NPP (glm.npp) --------------------------------------------------------------------
# One historical study, no covariates: everything below is a one- or two-dimensional integral, computed on grids.
# intercept alpha ~ N(0, 1.8^2), treatment log OR gamma ~ N(0, 10^2); L0 = the history's Bernoulli likelihood of alpha.
npp_one_ds <- function(x0 = 30, n0 = 100, xc = 9, nc = 30, xt = 30, nt = 60)
  rec_binary(hist = list(list(study_id = "H1", arm = "control", n = n0, x = x0)), xc = xc, nc = nc, xt = xt, nt = nt)
npp_grid_reference <- function(ds, a = 1, b = 1) {
  h <- ds$historical[[1]]; cc <- ds$current$control; tt <- ds$current$treatment
  al <- seq(-9, 9, length.out = 3601); ga <- seq(-12, 12, length.out = 2401); da <- diff(al[1:2]); dg <- diff(ga[1:2])
  ll <- function(x, n, eta) x * plogis(eta, log.p = TRUE) + (n - x) * plogis(-eta, log.p = TRUE)
  lpa <- dnorm(al, 0, 1.8, log = TRUE)
  # treatment likelihood integrated over gamma for every alpha (log scale, by rows)
  lt <- vapply(al, function(a1) { v <- ll(tt$x, tt$n, a1 + ga) + dnorm(ga, 0, 10, log = TRUE); m <- max(v); m + log(sum(exp(v - m)) * dg) }, 0)
  l0 <- ll(h$x, h$n, al); lc <- ll(cc$x, cc$n, al)
  logC <- function(a0) { v <- a0 * l0 + lpa; m <- max(v); m + log(sum(exp(v - m)) * da) }
  a0s <- seq(0.0005, 0.9995, by = 0.001)
  lw <- vapply(a0s, function(a0) { v <- a0 * l0 + lpa + lc + lt; m <- max(v); m + log(sum(exp(v - m)) * da) - logC(a0) }, 0) + dbeta(a0s, a, b, log = TRUE)
  w <- exp(lw - max(lw)); w <- w / sum(w)
  pc <- vapply(a0s, function(a0) { v <- a0 * l0 + lpa + lc + lt; e <- exp(v - max(v)); sum(e * plogis(al)) / sum(e) }, 0)
  list(logC = logC, a0_mean = sum(w * a0s), a0_sd = sqrt(sum(w * a0s^2) - sum(w * a0s)^2), pc_mean = sum(w * pc))
}

test_that("binary NPP: log C(a0) by bridge sampling equals the one-dimensional integral", {
  skip_if_not(hd_ok(), no_hd)
  ds <- npp_one_ds()
  ref <- npp_grid_reference(ds)
  f <- pp_hdbayes_fit(ds, list(mcmc = hd_fast), example_estimand(), example_execution(21), "npp")
  lg <- f$lognc
  expect_true(lg$resolved)
  ok <- lg$a0_grid > 0
  exact <- vapply(lg$a0_grid[ok], ref$logC, 0)
  expect_lt(max(abs(lg$lognc_by_study[ok, 1] - exact)), 0.02)
  expect_equal(lg$lognc_by_study[!ok, 1], 0)
})

test_that("binary NPP: the a0 posterior and the control rate equal the grid integral; a conflicting study gets less a0", {
  skip_if_not(hd_ok(), no_hd)
  for (x0 in c(30, 55)) {
    ds <- npp_one_ds(x0 = x0)
    ref <- npp_grid_reference(ds)
    r <- run_configuration(hd_env("NPP", list(mcmc = list(chains = 4, iter = 3000, warmup = 1000))), ds)
    expect_equal(r$status, "ok"); expect_equal(r$engine$name, "hdbayes")
    cd <- r$borrowing$conflict_diagnostics
    a0 <- cd$a0_posterior_mean_by_study$H1
    expect_lt(abs(a0 - ref$a0_mean), 0.1 * ref$a0_sd + 0.01, label = sprintf("a0, x0 = %d", x0))
    expect_lt(abs(r$estimates$p_control$mean - ref$pc_mean), 0.1 * r$estimates$p_control$sd + 0.004, label = sprintf("p_control, x0 = %d", x0))
    if (x0 == 30) a_agree <- a0 else expect_lt(a0, a_agree - 0.15)
    expect_match(r$borrowing$prior_description, "hdbayes glm.npp")
    expect_equal(r$borrowing$prior_ess[[1]]$value, a0 * 100, tolerance = 1e-12)
  }
})

test_that("binary NPP with two studies: one a0 per study, each with its own C(a0); identical studies get the same a0", {
  skip_if_not(hd_ok(), no_hd)
  same <- rec_binary(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 30), list(study_id = "H2", arm = "control", n = 100, x = 30)))
  r <- run_configuration(hd_env("NPP", list(mcmc = list(chains = 4, iter = 3000, warmup = 1000))), same)
  m <- unlist(r$borrowing$conflict_diagnostics$a0_posterior_mean_by_study)
  s <- unlist(r$borrowing$conflict_diagnostics$a0_posterior_sd_by_study)
  expect_lt(abs(m[1] - m[2]), 4 * max(s) / sqrt(1000))
  expect_length(r$borrowing$conflict_diagnostics$lognc_by_study, 2)
  expect_equal(r$borrowing$conflict_diagnostics$lognc_by_study[[1]], r$borrowing$conflict_diagnostics$lognc_by_study[[2]])   # same data, same cache
  mixed <- rec_binary(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 30), list(study_id = "H2", arm = "control", n = 100, x = 60)))
  m2 <- unlist(run_configuration(hd_env("NPP", list(mcmc = hd_fast)), mixed)$borrowing$conflict_diagnostics$a0_posterior_mean_by_study)
  expect_lt(m2[2], m2[1] - 0.15)
})

test_that("binary NPP with covariates: the records' covariates are fitted, and Beta priors at the ends approach PP_FIXED a0 = 0 / 1", {
  skip_if_not(hd_ok(), no_hd)
  ds <- pl_binary_ds()
  r <- run_configuration(hd_env("NPP", list(mcmc = hd_fast)), ds)
  expect_equal(r$status, "ok")
  expect_equal(vapply(r$borrowing$conflict_diagnostics$covariates, `[[`, "", "name"), c("x1", "x2", "x3", "x4"))
  for (end in list(list(ab = c(2000, 1), a0 = 1), list(ab = c(1, 2000), a0 = 0))) {
    n <- run_configuration(hd_env("NPP", list(a0_prior = list(dist = "beta", a = end$ab[1], b = end$ab[2]), mcmc = hd_fast)), ds)
    p <- run_configuration(hd_env("PP_FIXED", list(a0 = end$a0, mcmc = hd_fast)), ds)
    for (q in c("p_control", "risk_difference")) near(n$estimates[[q]], p$estimates[[q]], k = 0.15, label = paste("NPP ends", end$a0, q))
  }
})

test_that("binary intercept prior N(0, 1.8^2): with no events and no borrowing the control rate is close to Beta(1, 1)'s", {
  skip_if_not(hd_ok(), no_hd)
  # 0 events in 30 current controls, a0 = 0: Beta(1, 1) gives a posterior mean of 1 / 32 = 0.031; N(0, 10^2) on the
  # logit gave 0.0035. Reference: the one-dimensional integral with the 1.8 prior.
  ds <- rec_binary(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 30)), xc = 0, nc = 30)
  r <- run_configuration(hd_env("PP_FIXED", list(a0 = 0, mcmc = list(chains = 4, iter = 3000, warmup = 1000))), ds)
  al <- seq(-15, 8, length.out = 20001); w <- exp(30 * plogis(-al, log.p = TRUE) + dnorm(al, 0, 1.8, log = TRUE))
  ref <- sum(w * plogis(al)) / sum(w)
  expect_lt(abs(r$estimates$p_control$mean - ref), 0.1 * r$estimates$p_control$sd + 4 * r$estimates$p_control$sd / sqrt(1000))
  expect_gt(r$estimates$p_control$mean, 0.02); expect_lt(r$estimates$p_control$mean, 0.045)
  expect_match(r$borrowing$prior_description, "N\\(0, 1.8\\^2\\)")
})

test_that("binary NPP, one study of one patient, programs loaded as executables alone: the Stan data keep their vector shapes; the grid fits' divergences are cached and reported", {
  skip_if_not(hd_ok(), no_hd)
  ds <- rec_binary(hist = list(list(study_id = "H1", arm = "control", n = 1, x = 1)), xc = 9, nc = 30, xt = 15, nt = 30)
  # a precompiled hdbayes program loaded without its source: cmdstanr then writes a plain length-1 vector as a scalar,
  # so a0_lower / a0_upper (one study) and y0 / offs0 (one patient) must be 1-d arrays
  e <- environment(pp_hdbayes_sample); orig <- e$pp_hdbayes_model
  assign("pp_hdbayes_model", function(cs, model) cmdstanr::cmdstan_model(exe_file = orig(cs, model)$exe_file()), envir = e)
  on.exit(assign("pp_hdbayes_model", orig, envir = e), add = TRUE)
  r1 <- engine_npp_hdbayes(ds, list(mcmc = hd_fast), example_estimand(), example_execution(31))
  r2 <- engine_npp_hdbayes(ds, list(mcmc = hd_fast), example_estimand(), example_execution(31))   # log C(a0) from the cache
  d1 <- r1$borrowing$conflict_diagnostics; d2 <- r2$borrowing$conflict_diagnostics
  expect_true(is.numeric(d1$lognc_divergent_transitions) && d1$lognc_divergent_transitions >= 0)
  expect_identical(d2$lognc_divergent_transitions, d1$lognc_divergent_transitions)
  expect_identical(d2$lognc_max_treedepth_hits, d1$lognc_max_treedepth_hits)
  expect_equal(r2$estimates, r1$estimates)
})

test_that("binary NPP: a setting of another engine is refused where the run is dispatched (direct runs and replayed envelopes)", {
  ds <- rec_binary(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 30)), xc = 9, nc = 30, xt = 15, nt = 30)
  refused <- function(params, pattern) {
    r <- run_configuration(hd_env("NPP", params), ds)
    expect_equal(r$status, "failed"); expect_match(r$error, pattern)
  }
  refused(list(grid_size = 401), "grid_size applies only for engine quadrature")
  refused(list(engine = "quadrature", a0_grid = c(0, 0.5, 1)), "a0_grid applies only for engine hdbayes")
  refused(list(engine = "quadrature", mcmc = list(chains = 2)), "mcmc applies only for engine hdbayes or BayesPPD or NPP")
  refused(list(engine = "BayesPPD", grid_size = 401), "grid_size applies only for engine quadrature")
  refused(list(engine = "NPP", a0_grid = c(0, 0.5, 1)), "a0_grid applies only for engine hdbayes")
  # direct calls of the engines (engine_npp_quadrature is exported) check their own settings too
  est <- example_estimand(); ex <- example_execution(31)
  expect_error(engine_npp_quadrature(ds, list(a0_grid = c(0, 0.5, 1)), est, ex), "a0_grid applies only for engine hdbayes")
  expect_error(engine_npp_quadrature(ds, list(mcmc = list(chains = 2)), est, ex), "mcmc applies only")
  expect_error(engine_npp_hdbayes(ds, list(grid_size = 401), est, ex), "grid_size applies only for engine quadrature")
  expect_error(engine_npp_bayesppd(ds, list(grid_size = 401), est, ex), "grid_size applies only for engine quadrature")
  expect_error(engine_npp_npp(ds, list(a0_grid = c(0, 0.5, 1)), est, ex), "a0_grid applies only for engine hdbayes")
  expect_true(npp_binary_settings_check(list(engine = "quadrature", grid_size = 401)))
  expect_true(npp_binary_settings_check(list(a0_grid = c(0, 0.5, 1), mcmc = list(chains = 2))))
})
