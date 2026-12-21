# RMAP with participant-level covariates (RMAP 1.8, 38_engine_rmap_hdbayes.R). Checked here: the engine's draws are the
# draws of a direct hdbayes::glm.rmap call with the same data, priors and seed; one historical study takes the
# one-study route (no MAP); adjust = false and datasets without covariates stay on RBesT; the settings the covariate route
# refuses. Needs hdbayes, cmdstanr and CmdStan (hdbayes ships its Stan models compiled at install).

rh_est <- example_estimand()
rh_ex <- function(seed = 7) list(seed = seed, n_draws = 4000, credible_level = 0.95)
rh_fast <- list(mcmc = list(chains = 2, iter = 1500, warmup = 500))
skip_hdbayes <- function() {
  skip_if_not_installed("hdbayes"); skip_if_not_installed("cmdstanr"); skip_if_not_installed("bridgesampling")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)), "CmdStan not available")
}

# synthetic_pscl_imbalanced_v1 (150 current-trial patients, 300 external controls of one study EXT1, covariates x1..x4),
# optionally with the external controls split into two studies EXT1 and EXT2 (alternate rows)
rh_binary <- function(two_studies = FALSE) {
  ds <- example_json("synthetic_pscl_imbalanced_v1")
  if (!two_studies) return(ds)
  df <- read_participant_level(ds)
  h <- which(df$source == "historical")
  df$study[h] <- ifelse(seq_along(h) %% 2 == 0, "EXT1", "EXT2")
  dir <- tempfile("rh"); dir.create(dir)
  utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"; attr(ds, "base_dir") <- dir
  agg <- function(s) { m <- df$source == "historical" & df$study == s; list(study_id = s, arm = "control", n = sum(m), x = sum(df$outcome[m])) }
  ds$historical <- list(agg("EXT1"), agg("EXT2"))
  ds
}

test_that("covariate frame: one data frame per study, covariates centred and per sd over all records", {
  cf <- rmap_covariate_frame(rh_binary(two_studies = TRUE))
  expect_named(cf$historical, c("EXT1", "EXT2"))
  expect_equal(nrow(cf$current), 150); expect_equal(vapply(cf$historical, nrow, 1L), c(EXT1 = 150L, EXT2 = 150L))
  all_x <- rbind(cf$current, cf$historical$EXT1, cf$historical$EXT2)
  for (k in cf$covariates) { expect_equal(mean(all_x[[k]]), 0, tolerance = 1e-12); expect_equal(stats::sd(all_x[[k]]), 1, tolerance = 1e-12) }
  expect_true(all(cf$historical$EXT1$trt == 0)); expect_setequal(unique(cf$current$trt), c(0, 1))
  expect_equal(deparse(cf$formula), "y ~ cov_1 + cov_2 + cov_3 + cov_4 + trt")
  expect_null(rmap_covariate_frame(rh_binary(), adjust = FALSE))
  no_cov <- rh_binary(); no_cov$participant_level$columns$covariates <- list()
  expect_null(rmap_covariate_frame(no_cov))
})

test_that("records without a study column cannot be split into several studies: RBesT without covariates, said in the warnings", {
  ds <- rh_binary(two_studies = TRUE)
  ds$participant_level$columns$study <- NULL
  cf <- rmap_covariate_frame(ds)
  expect_match(cf$why, "study column")
})

test_that("covariate route refuses robust_weight outside [0, 1] and too few draws", {
  expect_error(rmap_hdbayes_settings_binary(list(robust_weight = -0.1), 2), "robust_weight must be in")
  expect_error(rmap_hdbayes_settings_binary(list(robust_weight = 1.1), 2), "robust_weight must be in")
  expect_error(rmap_hdbayes_settings_binary(list(mcmc = list(chains = 2, iter = 600, warmup = 200)), 2), "1000 retained draws")
  expect_error(rmap_hdbayes_settings_binary(list(covariate_prior_scale = 0), 2), "covariate_prior_scale")
  st <- rmap_hdbayes_settings_binary(list(trt_prior = list(mean = 0, sd = 5)), 2)
  expect_equal(st$meta_sd, c(2, 10, 10, 5)); expect_equal(st$vague_sd, st$meta_sd); expect_equal(st$w_rob, 0.2)
  expect_equal(st$sampling, 4000); expect_equal(st$tau_scale, 1)
})

test_that("several historical studies: the engine's draws are those of a direct hdbayes::glm.rmap call (same data, priors, seed)", {
  skip_hdbayes()
  ds <- rh_binary(two_studies = TRUE)
  out <- engine_rmap_rbest(ds, rh_fast, rh_est, rh_ex())
  cd <- out$borrowing$conflict_diagnostics
  expect_equal(cd$route, "hdbayes::glm.rmap"); expect_equal(cd$n_historical_studies, 2L)
  expect_equal(vapply(cd$covariates, `[[`, "", "name"), c("x1", "x2", "x3", "x4"))
  expect_match(out$borrowing$prior_description, "glm.rmap")
  # the same call by hand
  cf <- rmap_covariate_frame(ds)
  set.seed(7)
  direct <- suppressWarnings(hdbayes::glm.rmap(cf$formula, stats::binomial("logit"), c(list(cf$current), unname(cf$historical)), w = 0.8,
                                               meta.mean.mean = rep(0, 6), meta.mean.sd = c(2, rep(10, 4), 10), meta.sd.mean = 0,
                                               meta.sd.sd = c(rep(1, 5), 1e-6 * 10),   # the treatment coefficient outside the heterogeneity
                                               norm.vague.mean = rep(0, 6), norm.vague.sd = c(2, rep(10, 4), 10),
                                               iter_warmup = 500, iter_sampling = 1000, chains = 2, seed = 7, refresh = 0, show_messages = FALSE))
  expect_equal(cd$posterior_informative_weight, direct$post.weight.bhm)
  d <- posterior::as_draws_df(direct$post.samples)
  X <- as.matrix(cf$current[, cf$covariates])
  g <- gcomp_draws(d[["(Intercept)"]], d[["trt"]], as.matrix(as.data.frame(d)[, cf$covariates]), X, "logit")
  expect_equal(out$estimates$risk_difference$mean, mean(g$difference))
  expect_equal(out$estimates$p_control$mean, mean(g$control))
  expect_gt(cd$posterior_informative_weight, 0.5)   # the two halves of one cohort agree, so the MAP part keeps its weight
  # robust_weight 0 (plain MAP) and 1 (vague only) pass through glm.rmap
  ends <- vapply(c(0, 1), function(w) engine_rmap_rbest(ds, c(rh_fast, list(robust_weight = w)), rh_est, rh_ex())$borrowing$conflict_diagnostics$posterior_informative_weight, 0)
  expect_equal(ends, c(1, 0))
})

# the same records with 18 more responders among the current controls: 40 of 50 (0.80) against 132 of 300 (0.44)
rh_conflict <- function() {
  ds <- rh_binary(); df <- read_participant_level(ds)
  flip <- which(df$source == "current" & df$arm == "control" & df$outcome == 0)[1:18]
  df$outcome[flip] <- 1L
  dir <- tempfile("rh"); dir.create(dir); utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"; attr(ds, "base_dir") <- dir
  ds$current$control$x <- 40
  ds
}

test_that("one historical study with covariates: no MAP; the vague part keeps the study's slopes and switches under conflict", {
  skip_hdbayes()
  out <- engine_rmap_rbest(rh_binary(), rh_fast, rh_est, rh_ex())
  cd <- out$borrowing$conflict_diagnostics
  expect_match(cd$route, "own current intercept and shared slopes")
  expect_match(out$borrowing$prior_description, "not a MAP prior")
  expect_match(out$borrowing$prior_description, "slopes always come from the history")
  expect_true(any(grepl("one historical study", out$warnings)))
  expect_equal(out$engine$package, "hdbayes")
  expect_gt(cd$posterior_informative_weight, 0.5)   # 22 of 50 against 132 of 300: no conflict, the pooled part keeps its weight
  # same seed, same numbers
  again <- engine_rmap_rbest(rh_binary(), rh_fast, rh_est, rh_ex())
  expect_identical(again$estimates$risk_difference$mean, out$estimates$risk_difference$mean)
  # clear conflict: the weight moves to the part with its own control level, as it does without covariates (RBesT)
  cf_out <- engine_rmap_rbest(rh_conflict(), rh_fast, rh_est, rh_ex())
  w_cov <- cf_out$borrowing$conflict_diagnostics$posterior_informative_weight
  w_rbest <- engine_rmap_rbest(rh_conflict(), c(rh_fast, list(adjust = FALSE)), rh_est, rh_ex())$borrowing$conflict_diagnostics$posterior_informative_weight
  expect_lt(w_cov, 0.2); expect_lt(w_rbest, 0.2)
  expect_gt(cf_out$estimates$p_control$mean, 0.65)   # follows the current controls (0.80), not the history (0.44)
  # the ends of robust_weight: 0 = pooled part only, 1 = own-control-level part only
  w0 <- engine_rmap_rbest(rh_conflict(), c(rh_fast, list(robust_weight = 0)), rh_est, rh_ex())$borrowing$conflict_diagnostics$posterior_informative_weight
  w1 <- engine_rmap_rbest(rh_conflict(), c(rh_fast, list(robust_weight = 1)), rh_est, rh_ex())$borrowing$conflict_diagnostics$posterior_informative_weight
  expect_equal(c(w0, w1), c(1, 0))
  # adjust = false: RBesT on the summary data, no covariates
  rbest <- engine_rmap_rbest(rh_binary(), c(rh_fast, list(adjust = FALSE)), rh_est, rh_ex())
  expect_equal(rbest$engine$package, "RBesT"); expect_null(rbest$borrowing$conflict_diagnostics$covariates)
})

test_that("continuous endpoint with covariates: the intercept centre is still required; the fit runs on hdbayes", {
  skip_hdbayes()
  ds <- example_json("synthetic_pscl_continuous_imbalanced_v1")
  est <- utils::modifyList(rh_est, list(quantity = "mean_difference"))
  expect_error(engine_rmap_rbest_normal(ds, rh_fast, est, rh_ex()), "centre of the prior on the intercept")
  out <- engine_rmap_rbest_normal(ds, c(rh_fast, list(beta_prior = list(mean = "historical_mean"))), est, rh_ex())
  expect_equal(out$engine$package, "hdbayes")
  expect_named(out$estimates, c("mean_control", "mean_treatment", "mean_difference"))
  expect_true(all(is.finite(unlist(out$estimates$mean_difference[c("mean", "sd")]))))
  expect_match(out$borrowing$prior_description, "pooled mean of all historical patients")
})

# the continuous example with the outcome (records and summaries) multiplied by k
rh_scaled <- function(k) {
  ds <- example_json("synthetic_pscl_continuous_imbalanced_v1"); df <- read_participant_level(ds)
  df$outcome <- df$outcome * k
  dir <- tempfile("rh"); dir.create(dir); utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"; attr(ds, "base_dir") <- dir
  for (a in c("treatment", "control")) { ds$current[[a]]$mean <- ds$current[[a]]$mean * k; ds$current[[a]]$sd <- ds$current[[a]]$sd * k }
  ds$historical <- lapply(ds$historical, function(h) { h$mean <- h$mean * k; h$sd <- h$sd * k; h })
  ds
}

test_that("continuous: the results do not depend on the outcome units (the variance prior scales with sigma_h^2)", {
  skip_hdbayes()
  est <- utils::modifyList(rh_est, list(quantity = "mean_difference"))
  pr <- c(rh_fast, list(beta_prior = list(mean = "historical_mean")))
  a <- engine_rmap_rbest_normal(rh_scaled(1), pr, est, rh_ex())
  b <- engine_rmap_rbest_normal(rh_scaled(10), pr, est, rh_ex())
  expect_lt(abs(b$estimates$mean_difference$mean / 10 - a$estimates$mean_difference$mean), 0.1 * a$estimates$mean_difference$sd)
  expect_equal(b$estimates$mean_difference$sd / 10, a$estimates$mean_difference$sd, tolerance = 0.05)
  expect_equal(b$borrowing$conflict_diagnostics$posterior_informative_weight, a$borrowing$conflict_diagnostics$posterior_informative_weight, tolerance = 0.05)
})

test_that("an outcome listed among the covariates is refused (it would be regressed on itself)", {
  ds <- rh_binary(); df <- read_participant_level(ds)
  ds$participant_level$columns$covariates <- list("outcome", "x1")
  expect_match(pl_issues(ds, df), "covariate outcome is also a record column", all = FALSE)
  cf <- rmap_covariate_frame(ds)
  expect_match(cf$why, "is also a record column")
})
