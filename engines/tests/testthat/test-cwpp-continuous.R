# CWPP on a continuous endpoint (38_engine_cwpp_continuous.R): the RWD_lang code (bayes_ppp_func.R, weighted_lm.stan).
# Checked here: steps 1 and 2 are the code's own functions (the engine's case weights equal a direct call); the case
# weight is the paper's Box p-value (eq. 4) for a normal predictive, 2 (1 - Phi(|y - mu| / sigma)) averaged over the
# parameter draws, up to the code's Monte Carlo error; the Gibbs draws centre on least squares; cwpp_weighted_lm.stan
# has the same log density as RWD_lang's weighted_lm.stan with two covariates (X, X_cat); and the wiring.

cwppc_ready <- function() all(vapply(c("MASS", "rstan"), requireNamespace, logical(1), quietly = TRUE)) && Sys.getenv("DYNBORROW_LOCAL_STAN") == "1"
CWPPC_SKIP <- "MASS / rstan not installed, or Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)"
cwppc_ds <- function() {
  p <- file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "examples", "datasets", "synthetic_pscl_continuous_imbalanced_v1.json")
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
cwppc_src <- function() {
  e <- new.env()
  sys.source(file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "codebase", "own_projects", "RWD_lang", "R", "func", "methods", "bayes_ppp_func.R"), envir = e)
  e
}
# the records built here independently of the engine
cwppc_parts <- function(ds) {
  df <- read_participant_level(ds)
  X <- as.matrix(df[, c("x1", "x2", "x3", "x4")])
  list(y = df$outcome, X = X, ctl = df$source == "current" & df$arm == "control", ext = df$source == "historical",
       z = as.integer(df$source == "current" & df$arm == "treatment"))
}
cwppc_cfg <- function(params = list(), rules = list(), seed = 11)
  list(config = list(config_id = "cwpp", method_id = "CWPP", role = "comparator", label = "CWPP", params = params),
       estimand = list(quantities = list("mean_difference")), execution = list(seed = seed, n_draws = 1000, credible_level = 0.95),
       decision_rules = rules, data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.2")

test_that("the case weights are the code's own: the same as calling compute_post_param_gibbs / compute_bayes_ppp_w directly", {
  skip_if_not(cwppc_ready(), CWPPC_SKIP)
  ds <- cwppc_ds(); d <- cwppc_parts(ds); e <- cwppc_src()
  Xc <- d$X; colnames(Xc) <- paste0("x", 1:4)
  post <- e$compute_post_param_gibbs(d$y[d$ctl], Xc[d$ctl, , drop = FALSE], seed = 11)
  a <- e$compute_bayes_ppp_w(d$y[d$ext], Xc[d$ext, , drop = FALSE], post, seed = 11)
  r <- engine_cwpp(ds, list(), list(), list(seed = 11, credible_level = 0.95))
  cw <- r$borrowing$conflict_diagnostics$case_weight
  expect_identical(c(cw$min, cw$mean, cw$max), c(min(a), mean(a), max(a)))
  expect_identical(r$borrowing$weight$value, mean(a))
  expect_equal(r$borrowing$conflict_diagnostics$n_external, sum(d$ext))
  expect_equal(nrow(post), 400)   # 2,000 kept, every 5th

  # the paper's Box p-value (eq. 4) for a normal predictive given the parameters is 2 (1 - Phi(|y - mu| / sigma)); the
  # code estimates it with 100 predictive draws per parameter draw and averages over the 400 draws
  B <- as.matrix(post[, c("(Intercept)", paste0("x", 1:4))])
  mu <- cbind(1, Xc[d$ext, ]) %*% t(B)
  exact <- rowMeans(2 * stats::pnorm(-abs(d$y[d$ext] - mu) / rep(post$sigma, each = sum(d$ext))))
  expect_lt(max(abs(a - exact)), 0.02)            # Monte Carlo: SD about sqrt(p (1 - p) / 40,000) <= 0.0025 per weight
  expect_lt(abs(mean(a) - mean(exact)), 0.002)

  # the Gibbs draws (beta ~ N(0, 10^6 I), 1/sigma^2 ~ Gamma(1, 1)) centre on the least-squares fit of the trial controls
  ols <- stats::lm(d$y[d$ctl] ~ Xc[d$ctl, ])
  expect_lt(max(abs(colMeans(B) - stats::coef(ols)) / sqrt(diag(stats::vcov(ols)))), 0.3)
})

test_that("cwpp_weighted_lm.stan has the log density of RWD_lang's weighted_lm.stan (two covariates X, X_cat)", {
  skip_if_not(cwppc_ready(), CWPPC_SKIP)
  set.seed(3)
  N <- 40; x <- rnorm(N); xc <- rbinom(N, 1, 0.4); z <- rbinom(N, 1, 0.5); w <- c(rep(1, 25), runif(15))
  y <- 1 + 0.5 * x + 0.3 * xc + 0.2 * z + rnorm(N, sd = 0.7)
  orig <- rstan::stan_model(file = file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "codebase", "own_projects", "RWD_lang", "R", "func", "methods", "weighted_lm.stan"))
  ours <- cwpp_cont_stan_model()
  fo <- suppressWarnings(rstan::sampling(orig, data = list(N = N, y = y, x = x, x_cat = xc, z = z, w = w), chains = 1, iter = 20, refresh = 0, seed = 1))
  fn <- suppressWarnings(rstan::sampling(ours, data = list(N = N, P = 2, y = y, X = cbind(x, xc), z = z, w = w), chains = 1, iter = 20, refresh = 0, seed = 1))
  for (k in 1:5) {
    th <- rnorm(1); b <- rnorm(1); b0 <- rnorm(1); g <- rnorm(1); s <- exp(rnorm(1, -0.3, 0.3))
    lo <- rstan::log_prob(fo, rstan::unconstrain_pars(fo, list(theta = th, beta = b, beta0 = b0, gamma = g, sig = s)))
    ln <- rstan::log_prob(fn, rstan::unconstrain_pars(fn, list(theta = th, beta = c(b, g), beta0 = b0, sig = s)))
    expect_equal(ln, lo, tolerance = 1e-10)
    # and the weighted likelihood written out: sum_i w_i log N(y_i; mu_i, s), the priors, the log-sigma Jacobian
    lr <- sum(w * stats::dnorm(y, b0 + th * z + b * x + g * xc, s, log = TRUE)) +
      sum(stats::dnorm(c(th, b, g, b0), 0, 1000, log = TRUE)) + stats::dcauchy(s, 0, 1000, log = TRUE) + log(s)
    if (k == 1) off <- ln - lr else expect_equal(ln - lr, off, tolerance = 1e-8)   # Stan drops the constants
  }
})

test_that("CWPP continuous fills the result schema through the runner", {
  skip_if_not(cwppc_ready(), CWPPC_SKIP)
  ds <- cwppc_ds()
  rules <- list(list(name = "better", quantity = "mean_difference", direction = "greater", threshold = 0))
  out <- run_configuration(cwppc_cfg(rules = rules), ds)
  expect_equal(out$status, "ok")
  md <- out$estimates$mean_difference
  expect_equal(md$basis, "mcmc"); expect_equal(md$interval$type, "equal_tailed_credible")
  expect_true(md$interval$lower < md$mean && md$mean < md$interval$upper)
  expect_equal(out$provenance$n_draws, 200L); expect_true(out$provenance$mc_se_mean_difference > 0)
  expect_equal(out$decision_probabilities[[1]]$basis, "mcmc")
  expect_true(is.numeric(out$decision_probabilities[[1]]$posterior_probability))
  cd <- out$borrowing$conflict_diagnostics
  expect_equal(cd$mcmc$chains, 1L); expect_equal(cd$mcmc$draws_retained, 200L)
  expect_true(cd$case_weight$min >= 0 && cd$case_weight$max <= 1)
  expect_true(cd$sigma_weighted_fit > 0 && cd$sigma_trial_only_least_squares > 0)
  expect_equal(out$borrowing$weight$definition, "cwpp_mean_case_weight")
  # the same seed gives the same result
  again <- run_configuration(cwppc_cfg(rules = rules), ds)
  expect_identical(again$estimates$mean_difference$mean, md$mean)
})

test_that("CWPP continuous refuses what it cannot run, before any fit", {
  skip_if_not_installed("MASS")
  ds <- cwppc_ds()
  expect_error(engine_cwpp(ds, list(p_star = 3), list(), list(seed = 1)), "takes no parameters.*p_star")
  expect_error(engine_cwpp(ds, list(), list(), list(seed = 1), list(list(name = "a", quantity = "mean_control", direction = "greater", threshold = 0))),
               "mean_difference only")
  nocov <- ds; nocov$participant_level$columns$covariates <- list()
  expect_error(engine_cwpp(nocov, list(), list(), list(seed = 1)), "at least one covariate")
  noext <- ds; noext$historical <- list()
  expect_error(engine_cwpp(noext, list(), list(), list(seed = 1)), "external")
  expect_error(engine_cwpp(ds, list(engine = "other"), list(), list(seed = 1)), "one engine, rstan")
  bin <- ds; bin$endpoint$type <- "binary"
  expect_error(engine_cwpp(bin, list(), list(), list(seed = 1)), "no binary version")
})
