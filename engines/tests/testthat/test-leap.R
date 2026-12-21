# LEAP (40_engine_leap.R): the engine is hdbayes glm.leap on the wrapper's design matrix with gamma capped at min(n/n0, 1);
# results equal a direct glm.leap call; a near-zero cap gives the current trial alone; refusals follow the paper.
# CmdStan fits: skipped without hdbayes and CmdStan.
skip_leap <- function() {
  skip_if_not_installed("hdbayes"); skip_if_not_installed("cmdstanr"); skip_if_not_installed("posterior")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)), "CmdStan not available")
}

leap_example <- function(name = "synthetic_pscl_balanced_v1") example_json(name)   # helper-continuous.R
leap_env <- function(params = list(), seed = 5)
  list(config = list(config_id = "leap", method_id = "LEAP", role = "primary", label = "LEAP", params = params),
       estimand = list(primary = "risk_difference", control_vague_prior = list(a = 1, b = 1), treatment_prior = list(a = 1, b = 1), credible_level = 0.95),
       execution = list(seed = seed, n_draws = 4000, credible_level = 0.95), decision_rules = list(),
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "test")
leap_light <- list(chains = 2, iter = 1500, warmup = 500)

test_that("LEAP refuses data it cannot fit: no records, no covariates, binary covariates only (binary), treated history", {
  ds <- leap_example()
  no_pl <- ds; no_pl$participant_level <- NULL
  expect_error(leap_frame(no_pl), "participant-level records")
  no_cov <- ds; no_cov$participant_level$columns$covariates <- list()
  expect_error(leap_frame(no_cov), "at least one covariate")
  bin_only <- ds; bin_only$participant_level$columns$covariates <- list("x3", "x4")   # 0/1 columns
  expect_error(leap_frame(bin_only), "more than two values")
  # a covariate that varies only in the current trial: the historical mixture sees binary covariates only
  df <- read_participant_level(ds); h <- df$source == "historical"
  df$x1[h] <- round(df$x1[h] > stats::median(df$x1[h])); df$x2[h] <- 0
  dir <- tempfile("leap"); dir.create(dir); utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  cur_only <- ds; cur_only$participant_level$path <- "p.csv"; attr(cur_only, "base_dir") <- dir
  expect_error(leap_frame(cur_only), "more than two values among the historical patients")
  # the outcome listed as a covariate would be regressed on itself (pl_issues)
  self <- ds; self$participant_level$columns$covariates <- list("x1", "outcome")
  expect_error(leap_frame(self), "covariate outcome is also a record column")
  lf <- leap_frame(ds)
  expect_true(all(lf$historical$trt == 0))
  expect_equal(unname(colMeans(rbind(lf$current, lf$historical)[, lf$covariates])), rep(0, length(lf$covariates)), tolerance = 1e-12)   # scaled over all records together
  st <- leap_settings(list(), nrow(lf$current), nrow(lf$historical))
  expect_equal(st$gamma_upper, min(nrow(lf$current) / nrow(lf$historical), 1))
  expect_equal(leap_settings(list(gamma_upper = 1), 150, 300)$gamma_upper, 1)
  expect_equal(leap_settings(list(), 300, 100)$gamma_upper, 1)                        # more current than historical patients
  expect_error(leap_settings(list(gamma_upper = 0), 150, 300), "gamma_upper")
  expect_error(leap_settings(list(gamma_prior = list(a = 0, b = 1)), 150, 300), "gamma_prior")
  expect_error(leap_settings(list(mcmc = list(chains = 1)), 150, 300), "two chains")
})

test_that("binary LEAP equals a direct hdbayes glm.leap call, gamma stays under its cap, risk difference averages over current patients", {
  skip_leap()
  ds <- leap_example()
  r <- run_configuration(leap_env(list(mcmc = leap_light)), ds)
  expect_equal(r$status, "ok")
  lf <- leap_frame(ds); n <- nrow(lf$current); n0 <- nrow(lf$historical)
  set.seed(5)
  d <- suppressWarnings(suppressMessages(hdbayes::glm.leap(formula = lf$formula, family = binomial(), data.list = list(lf$current, lf$historical), K = 2,
         prob.conc = c(1, 1), gamma.lower = 0, gamma.upper = min(n / n0, 1), iter_warmup = 500, iter_sampling = 1000, chains = 2,
         seed = 5, refresh = 0, show_messages = FALSE, adapt_delta = 0.8, output_dir = tempdir())))
  X <- as.matrix(lf$current[, lf$covariates])
  g <- gcomp_draws(d[["(Intercept)"]], d[["trt"]], as.matrix(as.data.frame(d)[, lf$covariates]), X, "logit")
  expect_equal(r$estimates$risk_difference$mean, mean(g$difference), tolerance = 1e-10)
  expect_equal(r$estimates$p_control$mean, mean(g$control), tolerance = 1e-10)
  cd <- r$borrowing$conflict_diagnostics
  expect_equal(cd$gamma_posterior_mean, mean(d[["probs[1]"]]), tolerance = 1e-12)
  expect_equal(cd$gamma_upper, min(n / n0, 1))
  expect_lte(cd$gamma_posterior_quantiles[3], cd$gamma_upper)
  expect_equal(r$borrowing$weight$definition, "leap_exchangeability_posterior_mean")
  expect_true(all(c("max_rhat", "min_ess_bulk", "divergent_transitions") %in% names(cd)))
})

test_that("continuous LEAP: results in the outcome's units; a near-zero cap gives the current trial's own regression", {
  skip_leap()
  ds <- leap_example("synthetic_pscl_continuous_imbalanced_v1")
  r <- run_configuration(leap_env(list(gamma_upper = 0.001, mcmc = list(chains = 2, iter = 3000, warmup = 1000))), ds)
  expect_equal(r$status, "ok")
  # with gamma at most 0.001 no historical patient is borrowed: the treatment coefficient is the current trial's least
  # squares one (flat-enough priors), in the outcome's units
  df <- read_participant_level(ds); cur <- df[df$source == "current", ]
  ls_fit <- stats::lm(outcome ~ x1 + x2 + x3 + x4 + I(arm == "treatment"), data = cur)
  b <- unname(stats::coef(ls_fit)[6]); se <- unname(sqrt(diag(stats::vcov(ls_fit)))[6])
  md <- r$estimates$mean_difference
  expect_lt(abs(md$mean - b), 0.1 * se + 4 * md$sd / sqrt(500))   # Monte Carlo error at an ESS of 500 or more
  expect_equal(md$sd, se, tolerance = 0.15)
  expect_lte(r$borrowing$conflict_diagnostics$gamma_posterior_quantiles[3], 0.001)
  # the default cap borrows: a narrower interval than the current trial alone
  r2 <- run_configuration(leap_env(list(mcmc = leap_light)), ds)
  expect_equal(r2$status, "ok")
  expect_lt(r2$estimates$mean_difference$sd, md$sd)
  expect_equal(r2$borrowing$conflict_diagnostics$gamma_upper, 0.5)
})
