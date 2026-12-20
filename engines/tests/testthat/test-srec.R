# SREC (34_engine_srec.R): the engine is wiring around the srEC wrappers in codebase/methods/B10_srec, which are checked
# against Sijia's runs there (eq4_se/test_srec_eq4.R against runs/5, boot/test_boot.R against runs/4). Here: the engine
# gives exactly what the wrappers give on the same data, refuses what it cannot run, and fills the result schema.

srec_ready <- function() {
  ok <- all(vapply(c("SelectiveIntegrative", "caret", "glmnet", "nleqslv", "survival"), requireNamespace, logical(1), quietly = TRUE))
  ok && "data_rt" %in% names(formals(SelectiveIntegrative::srEC))
}
srec_env_cfg <- function(params = list(), estimand = list(), rules = list(), seed = 7)
  list(config = list(config_id = "srec", method_id = "SREC", role = "comparator", label = "srEC", params = params),
       estimand = estimand, execution = list(seed = seed, n_draws = 1000, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
srec_cont_ds <- function() {
  p <- file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "examples", "datasets", "synthetic_pscl_continuous_imbalanced_v1.json")
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
# the records as srEC's lists, built here independently of the engine
srec_cont_lists <- function(ds, shift = 0) {
  df <- read_participant_level(ds); cur <- df$source == "current"
  X <- as.matrix(df[, c("x1", "x2", "x3", "x4")]); y <- df$outcome + shift * !cur
  list(rt = list(X = cbind(1, X[cur, ]), A = as.integer(df$arm[cur] == "treatment"), Y = y[cur]),
       ec = list(X = cbind(1, X[!cur, ]), Y = y[!cur]))
}

test_that("SREC refuses a binary endpoint and records without covariates", {
  r <- run_configuration(srec_env_cfg(), example_dataset())
  expect_equal(r$status, "failed")
  expect_match(r$error, "no binary version")
  expect_error(engine_srec(example_dataset(), list(), list(), list(seed = 1)), "no binary version")
  skip_if_not(srec_ready(), "SelectiveIntegrative 2.0 / caret / glmnet / nleqslv / survival not installed")
  ds <- srec_cont_ds(); ds$participant_level$columns$covariates <- list()
  expect_error(engine_srec(ds, list(), list(), list(seed = 1)), "at least one covariate")
})

test_that("continuous SREC equals srec_eq4() (Eq. 4 SE) and srec_bc_boot() (bootstrap option) on the same data", {
  skip_if_not(srec_ready(), "SelectiveIntegrative 2.0 / caret / glmnet / nleqslv / survival not installed")
  ds <- srec_cont_ds(); e <- srec_load(); d <- srec_cont_lists(ds)
  rules <- list(list(name = "superiority", quantity = "mean_difference", direction = "greater", threshold = 0, probability = 0.975))
  r <- run_configuration(srec_env_cfg(rules = rules), ds)
  expect_equal(r$status, "ok"); expect_null(r$error)
  set.seed(7)
  ref <- suppressWarnings(e$srec_eq4_finish(e$srec_fun(data_rt = d$rt, data_ec = list(list(X = d$ec$X, A = 0, Y = d$ec$Y)), method = "glm")))
  m <- r$estimates$mean_difference
  expect_equal(m$estimate, as.numeric(ref$est$ACW.final), tolerance = 1e-12)
  expect_equal(m$se, as.numeric(ref$sd$ACW.final), tolerance = 1e-12)
  expect_equal(m$interval$upper - m$interval$lower, 2 * qnorm(0.975) * m$se, tolerance = 1e-12)
  expect_equal(r$borrowing$weight$value, ref$n_borrowed)
  expect_equal(r$borrowing$weight$definition, "selected_external_count")
  expect_equal(r$borrowing$conflict_diagnostics$n_external, 300)
  expect_equal(r$frequentist_decisions[[1]]$p_value, pnorm(m$estimate / m$se, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(names(r$estimates), "mean_difference")
  # bootstrap option: same estimate, SE = srec_bc_boot()'s with the same seed and the Eq. (4) fit
  rb <- run_configuration(srec_env_cfg(params = list(se_method = "bootstrap", n_boot = 4)), ds)
  expect_equal(rb$status, "ok")
  set.seed(7)
  bb <- suppressWarnings(e$srec_bc_boot(d$rt, d$ec, B = 4, seed = 7, method = "glm", srec_fun = e$srec_fun))
  expect_equal(rb$estimates$mean_difference$estimate, m$estimate, tolerance = 1e-12)
  expect_equal(rb$estimates$mean_difference$se, unname(bb$se[["ACW.final"]]), tolerance = 1e-12)
  expect_equal(rb$borrowing$conflict_diagnostics$bootstrap$n_ok, 4)
  expect_match(run_configuration(srec_env_cfg(params = list(se_method = "jackknife")), ds)$error, "eq4' or 'bootstrap'")
})

test_that("continuous SREC with no external control kept reports the trial-only AIPW", {
  skip_if_not(srec_ready(), "SelectiveIntegrative 2.0 / caret / glmnet / nleqslv / survival not installed")
  ds <- srec_cont_ds(); df <- read_participant_level(ds)
  df$outcome[df$source == "historical"] <- df$outcome[df$source == "historical"] + 50
  dir <- tempfile("srec"); dir.create(dir); utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"; ds$historical[[1]]$mean <- ds$historical[[1]]$mean + 50; attr(ds, "base_dir") <- dir
  r <- run_configuration(srec_env_cfg(), ds)
  expect_equal(r$status, "ok")
  cd <- r$borrowing$conflict_diagnostics
  expect_equal(cd$n_borrowed, 0)
  expect_equal(r$estimates$mean_difference$estimate, cd$trial_only_aipw$estimate, tolerance = 1e-12)
  expect_equal(r$estimates$mean_difference$se, cd$trial_only_aipw$se, tolerance = 1e-12)
})

test_that("survival SREC equals srec_surv_boot() on the same data and grid", {
  skip_if_not(srec_ready(), "SelectiveIntegrative 2.0 / caret / glmnet / nleqslv / survival not installed")
  set.seed(20261220)
  n_rt <- 150; n_ec <- 150
  x1 <- rnorm(n_rt + n_ec, c(rep(0, n_rt), rep(0.3, n_ec))); x2 <- rbinom(n_rt + n_ec, 1, 0.5)
  cur <- rep(c(TRUE, FALSE), c(n_rt, n_ec)); A <- c(rbinom(n_rt, 1, 2 / 3), rep(0, n_ec))
  bad <- !cur & runif(n_rt + n_ec) < 0.3
  t_ev <- rexp(n_rt + n_ec, 0.2 * exp(0.3 * x1 + 0.2 * x2 - 0.5 * A + log(2) * bad)); cens <- runif(n_rt + n_ec, 4, 8)
  tm <- pmin(t_ev, cens); ev <- as.integer(t_ev <= cens)
  df <- data.frame(id = seq_along(tm), source = ifelse(cur, "current", "historical"), arm = ifelse(A == 1, "treatment", "control"),
                   time = tm, event = ev, x1 = x1, x2 = x2)
  dir <- tempfile("srecsurv"); dir.create(dir); utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds <- surv_dataset(breaks = c(0, 2, 4, 6))
  ds$current$treatment$n <- sum(cur & A == 1); ds$current$control$n <- sum(cur & A == 0)
  ds$participant_level <- list(path = "p.csv", columns = list(id = "id", source = "source", arm = "arm", time = "time", event = "event", covariates = list("x1", "x2")))
  attr(ds, "base_dir") <- dir
  est <- list(t_star = 4)
  res <- engine_srec(ds, list(n_boot = 3, n_grid = 4), est, list(seed = 5, credible_level = 0.95),
                     rules = list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0)))
  e <- srec_load()
  rt <- data.frame(Y = tm[cur], D = ev[cur], X1 = x1[cur], X2 = x2[cur], A = A[cur])
  ec <- data.frame(Y = tm[!cur], D = ev[!cur], X1 = x1[!cur], X2 = x2[!cur])
  set.seed(5)
  ref <- e$srec_surv_boot(rt, ec, k_grid = 1:4, X.pred.R = c("X1", "X2"), X.pred.A = c("X1", "X2"), X.pred.c = c("X1", "X2"),
                          X.pred.f = c("A", "X1", "X2"), B = 3, level = 0.95, seed = 5)
  m <- res$estimates$rmst_difference
  expect_equal(m$estimate, unname(ref$est[["adapt"]]), tolerance = 1e-12)
  expect_equal(m$se, unname(ref$se[["adapt"]]), tolerance = 1e-12)
  expect_equal(res$borrowing$weight$value, ref$n_borrowed)
  expect_equal(res$survival$t_star, 4)
  expect_false(res$survival$log_hr$computed)
  expect_match(res$warnings, "decision rule 'hr' on log_hr not evaluated")
})
