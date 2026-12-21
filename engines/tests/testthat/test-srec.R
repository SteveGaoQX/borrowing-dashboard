# SREC (34_engine_srec.R): the engine is wiring around the srEC wrappers in codebase/methods/B10_srec, which are checked
# against Sijia's runs there (eq4_se/test_srec_eq4.R against runs/5, boot/test_boot.R against runs/4). Here: the engine
# gives exactly what the wrappers give on the same data, refuses what it cannot run, and fills the result schema.

srec_ready <- function() {
  ok <- all(vapply(c("SelectiveIntegrative", "caret", "glmnet", "nleqslv", "survival"), requireNamespace, logical(1), quietly = TRUE))
  ok && "data_rt" %in% names(formals(SelectiveIntegrative::srEC))
}
# survival needs the Studio's snapshot 2.0.1 (Cox risk with reference = 'zero')
srec_surv_ready <- function() srec_ready() && utils::packageVersion("SelectiveIntegrative") >= "2.0.1"
SREC_SURV_SKIP <- "SelectiveIntegrative 2.0.1 (the Studio's snapshot) / caret / glmnet / nleqslv / survival not installed"
# what engine_srec() fits for survival: each record's own follow-up in units of t* (times within 1e-9 of a grid point put
# on it; records beyond the last break not cut), covariates centred at their trial-and-external mean, grid
# (1..n_grid)/n_grid, RMST converted back
srec_surv_ref <- function(f, ts, ng, B, seed = 5) {
  e <- srec_load(); k <- seq_len(ng) / ng; k[ng] <- 1
  mu <- colMeans(rbind(f$rt[c("X1", "X2")], f$ec[c("X1", "X2")]))
  sc <- function(d) { y <- d$Y / ts; for (g in k) y[abs(y - g) <= 1e-9] <- g; d$Y <- y
                      d$X1 <- d$X1 - mu[["X1"]]; d$X2 <- d$X2 - mu[["X2"]]; d }
  r <- e$srec_surv_boot(sc(f$rt), sc(f$ec), k_grid = k, X.pred.R = c("X1", "X2"), X.pred.A = c("X1", "X2"), X.pred.c = c("X1", "X2"),
                        X.pred.f = c("A", "X1", "X2"), B = B, level = 0.95, seed = seed)
  r$est <- r$est * ts; r$se <- r$se * ts; r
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
  # the outcome or a design column listed as a covariate
  ds <- srec_cont_ds(); ds$participant_level$columns$covariates <- list("x1", "outcome")
  expect_error(engine_srec(ds, list(), list(), list(seed = 1)), "covariate outcome is also a record column")
  ds <- srec_cont_ds(); ds$participant_level$columns$covariates <- list("x1", "study")
  expect_error(engine_srec(ds, list(), list(), list(seed = 1)), "covariate study is also a record column")
  # continuous: exactly one external study
  ds <- srec_cont_ds(); ds$historical <- list(ds$historical[[1]], ds$historical[[1]])
  expect_error(engine_srec(ds, list(), list(), list(seed = 1)), "exactly one external study")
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
  # the full-borrowing ACW is still reported: srEC(selective = FALSE) on the same data
  expect_true(is.finite(cd$full_borrowing_acw$estimate) && is.finite(cd$full_borrowing_acw$se))
  e <- srec_load(); d <- srec_cont_lists(srec_cont_ds(), shift = 50)
  full <- suppressWarnings(e$srec_fun(data_rt = d$rt, data_ec = list(list(X = d$ec$X, A = 0, Y = d$ec$Y)), method = "glm", selective = FALSE))
  expect_equal(cd$full_borrowing_acw$estimate, as.numeric(full$est$ACW), tolerance = 1e-12)
})

# simulated survival records (150 trial + 150 external, 30 % of the external controls with a doubled hazard) as a dataset
# whose one external study is participant-level; `shift` moves every time later, `early` puts one trial control at 0.01
srec_surv_fixture <- function(shift = 0, early = FALSE, covariates = list("x1", "x2"), at = NULL, cap_treated = NULL,
                              scale = 1, x_shift = 0, early_at = 0.01) {
  set.seed(20261220)
  n_rt <- 150; n_ec <- 150
  x1 <- rnorm(n_rt + n_ec, c(rep(0, n_rt), rep(0.3, n_ec))); x2 <- rbinom(n_rt + n_ec, 1, 0.5)
  cur <- rep(c(TRUE, FALSE), c(n_rt, n_ec)); A <- c(rbinom(n_rt, 1, 2 / 3), rep(0, n_ec))
  bad <- !cur & runif(n_rt + n_ec) < 0.3
  t_ev <- rexp(n_rt + n_ec, 0.2 * exp(0.3 * x1 + 0.2 * x2 - 0.5 * A + log(2) * bad)); cens <- runif(n_rt + n_ec, 4, 8)
  tm <- pmin(t_ev, cens) + shift; ev <- as.integer(t_ev <= cens)
  if (early) { i <- which(cur & A == 0)[1]; tm[i] <- early_at; ev[i] <- 1L }
  if (!is.null(at)) { i <- c(which(cur & A == 0)[2], which(cur & A == 1)[2]); tm[i] <- at; ev[i] <- 1L }   # tied deaths at `at`
  if (!is.null(cap_treated)) { i <- cur & A == 1 & tm > cap_treated; tm[i] <- cap_treated; ev[i] <- 0L }      # shorter follow-up
  brk <- c(0, 2, 4, 6)
  tm <- tm * scale; x1 <- x1 + x_shift               # the same data in another time unit, or with x1's zero moved
  df <- data.frame(id = seq_along(tm), source = ifelse(cur, "current", "historical"), arm = ifelse(A == 1, "treatment", "control"),
                   time = tm, event = ev, x1 = x1, x2 = x2)
  dir <- tempfile("srecsurv"); dir.create(dir); utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds <- surv_dataset(breaks = brk * scale)
  ds$current$treatment$n <- sum(cur & A == 1); ds$current$control$n <- sum(cur & A == 0)
  ds$historical <- list(list(study_id = "H1", arm = "control", format = "participant_level", n = n_ec))
  ds$participant_level <- list(path = "p.csv", columns = list(id = "id", source = "source", arm = "arm", time = "time", event = "event", covariates = covariates))
  attr(ds, "base_dir") <- dir
  ds$current$treatment$max_followup <- max(tm[cur & A == 1]); ds$current$control$max_followup <- max(tm[cur & A == 0])
  last <- tail(brk, 1) * scale                          # the engine keeps follow-up beyond the last break as it is
  list(ds = ds, rt = data.frame(Y = tm[cur], D = ev[cur], X1 = x1[cur], X2 = x2[cur], A = A[cur]),
       ec = data.frame(Y = tm[!cur], D = ev[!cur], X1 = x1[!cur], X2 = x2[!cur]), n_over = sum(tm > last))
}

test_that("survival SREC equals srec_surv_boot() on the same data and grid", {
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  f <- srec_surv_fixture(); ds <- f$ds; rt <- f$rt; ec <- f$ec
  est <- list(t_star = 4)
  res <- engine_srec(ds, list(n_boot = 3, n_grid = 4), est, list(seed = 5, credible_level = 0.95),
                     rules = list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0)))
  ref <- srec_surv_ref(f, ts = 4, ng = 4, B = 3)
  m <- res$estimates$rmst_difference
  expect_equal(m$estimate, unname(ref$est[["adapt"]]), tolerance = 1e-12)
  expect_equal(m$se, unname(ref$se[["adapt"]]), tolerance = 1e-12)
  expect_equal(res$borrowing$weight$value, ref$n_borrowed)
  expect_equal(res$survival$t_star, 4)
  expect_false(res$survival$log_hr$computed)
  expect_match(res$warnings, "decision rule 'hr' on log_hr not evaluated", all = FALSE)
  expect_true(f$n_over > 0)                          # the fixture follows patients to 8, beyond the last break 6
  expect_true(sprintf("srEC: %d record(s) are followed beyond the last time break 6; srEC keeps their own follow-up in its event and censoring models (the estimate uses times up to t* only)", f$n_over) %in% res$warnings)
  expect_match(res$borrowing$weight$note, "Every record, borrowed or not, enters the trial-membership model and the Cox models for events and for censoring")
})

test_that("survival SREC puts a warning first when an arm of the current trial has no events", {
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  f <- srec_surv_fixture(); ds <- f$ds
  res <- engine_srec(ds, list(n_boot = 3, n_grid = 4), list(t_star = 4), list(seed = 5, credible_level = 0.95))
  expect_false(any(grepl("has 0 events|have 0 events", res$warnings)))
  p <- file.path(attr(ds, "base_dir"), "p.csv"); df <- utils::read.csv(p)
  for (a in c("treatment", "control")) {
    d0 <- df; d0$event[d0$source == "current" & d0$arm == a] <- 0L; utils::write.csv(d0, p, row.names = FALSE)
    res <- engine_srec(ds, list(n_boot = 3, n_grid = 4), list(t_star = 4), list(seed = 5, credible_level = 0.95))
    expect_true(is.finite(res$estimates$rmst_difference$estimate))          # reported, not refused
    expect_match(res$warnings[[1]], sprintf("^srEC: the current %s arm has 0 events", a))
  }
})

test_that("survival SREC refuses one covariate, a design column as covariate and external interval summaries", {
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  ex <- list(seed = 5, credible_level = 0.95)
  # one covariate: srEC_Surv's dat[, "X1"] loses the column name and its Cox prediction fails, so it is refused
  f <- srec_surv_fixture(covariates = list("x1"))
  expect_error(engine_srec(f$ds, list(n_boot = 2, n_grid = 4), list(t_star = 4), ex), "at least two covariates")
  e <- srec_load()                                # the package failure the refusal stands in for
  expect_error(suppressWarnings(SelectiveIntegrative::srEC_Surv(f$rt[, c("Y", "D", "X1", "A")], f$ec[, c("Y", "D", "X1")], k_grid = 1:4,
                X.pred.R = "X1", X.pred.A = "X1", X.pred.c = "X1", X.pred.f = c("A", "X1"))))
  f <- srec_surv_fixture(covariates = list("x1", "time"))
  expect_error(engine_srec(f$ds, list(n_boot = 2, n_grid = 4), list(t_star = 4), ex), "covariate time is also a record column")
  f <- srec_surv_fixture(); f$ds$historical[[1]]$format <- "interval_summary"
  expect_error(engine_srec(f$ds, list(n_boot = 2, n_grid = 4), list(t_star = 4), ex), "interval summaries only: H1")
})

test_that("survival SREC: a first grid point before the earliest follow-up is refused; in a resample it is counted", {
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  ex <- list(seed = 5, credible_level = 0.95)
  # every time >= 0.5 and t*/n_grid = 0.4: the package would fail (findInterval index 0); the engine says why
  f <- srec_surv_fixture(shift = 0.5)
  expect_error(engine_srec(f$ds, list(n_boot = 2, n_grid = 10), list(t_star = 4), ex), "first time-grid point t\\*/n_grid = 0.4 is before the earliest follow-up time")
  e <- srec_load()
  expect_error(suppressWarnings(SelectiveIntegrative::srEC_Surv(f$rt, f$ec, k_grid = 0.4 * 1:10, X.pred.R = c("X1", "X2"), X.pred.A = c("X1", "X2"),
                X.pred.c = c("X1", "X2"), X.pred.f = c("A", "X1", "X2"))), "subscript out of bounds")
  # one trial control at 0.01, every other time >= 0.5: resamples without that patient cannot be fitted on this grid;
  # they are counted with their reason and named in a warning, the others give the SE
  f <- srec_surv_fixture(shift = 0.5, early = TRUE)
  res <- engine_srec(f$ds, list(n_boot = 6, n_grid = 10), list(t_star = 4), ex)
  bt <- res$borrowing$conflict_diagnostics$bootstrap
  n_early <- bt$errors[["first grid point before the earliest follow-up time"]] %||% 0
  expect_gt(n_early, 0)
  expect_equal(bt$n_ok + n_early, 6)
  expect_match(res$warnings, sprintf("srEC bootstrap: %d of 6 resamples failed", n_early), fixed = TRUE, all = FALSE)
  expect_true(is.finite(res$estimates$rmst_difference$se))
})

test_that("survival SREC: the last grid point is exactly t* (tied deaths there count); t* beyond follow-up is refused", {
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  ex <- list(seed = 5, credible_level = 0.95)
  ts <- 1.35; ng <- 3L
  expect_false((ts * seq_len(ng) / ng)[ng] == ts)          # the multiply-then-divide grid misses t* in the last digit
  f <- srec_surv_fixture(at = ts)                          # a trial control and a treated patient die exactly at t*
  res <- engine_srec(f$ds, list(n_boot = 2, n_grid = ng), list(t_star = ts), ex)
  ref <- srec_surv_ref(f, ts = ts, ng = ng, B = 2)
  expect_equal(res$estimates$rmst_difference$estimate, unname(ref$est[["adapt"]]), tolerance = 1e-12)
  # the treated arm followed only to 3: t* = 4 is beyond the shorter arm's follow-up
  f <- srec_surv_fixture(cap_treated = 3)
  expect_error(engine_srec(f$ds, list(n_boot = 2, n_grid = 4), list(t_star = 4), ex), "t\\* = 4 is beyond the follow-up of the current trial")
})

test_that("srEC fit warnings: the point fit's kept one by one, the bootstrap's summed up by kind", {
  w <- srec_capture({ warning("glm.fit: fitted probabilities numerically 0 or 1 occurred"); 3 })
  expect_equal(w$value, 3); expect_equal(w$warnings, "glm.fit: fitted probabilities numerically 0 or 1 occurred")
  lines <- srec_warning_lines(c("a", "a", "b"), c("Loglik converged before variable 1; coefficient may be infinite.",
                                                  "Loglik converged before variable 2; coefficient may be infinite.", "c"))
  expect_equal(lines[1:2], c("srEC point fit: a", "srEC point fit: b"))
  expect_equal(lines[3], "srEC bootstrap: warnings in the resamples, by kind: Loglik converged before variable #; coefficient may be infinite. (2); c (1)")
  expect_length(srec_warning_lines(character(), character()), 0)
})

test_that("survival SREC: the same data in days or months, or with a covariate's zero moved, give the same result", {
  # srEC_Surv's augmentation is multiplied by the gap between follow-up times (the engine gives it time in units of t*),
  # and its Cox risk had another reference than its baseline hazard (snapshot 2.0.1: reference = 'zero')
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  ex <- list(seed = 5, credible_level = 0.95); pr <- list(n_boot = 2, n_grid = 4)
  run <- function(f, ts) engine_srec(f$ds, pr, list(t_star = ts), ex)
  base <- run(srec_surv_fixture(), 4)
  days <- run(srec_surv_fixture(scale = 30.4375), 4 * 30.4375)
  aged <- run(srec_surv_fixture(x_shift = 60), 4)
  year <- run(srec_surv_fixture(x_shift = 2000), 4)     # far from 0: without centring the Cox risk would overflow
  b <- base$estimates$rmst_difference
  for (o in list(list(days, 30.4375), list(aged, 1), list(year, 1))) {
    m <- o[[1]]$estimates$rmst_difference
    expect_equal(m$estimate / o[[2]], b$estimate, tolerance = 1e-8)
    expect_equal(m$se / o[[2]], b$se, tolerance = 1e-8)
    expect_identical(o[[1]]$borrowing$weight$value, base$borrowing$weight$value)
  }
})

test_that("survival SREC at the default t* = the last break: records followed beyond it keep their own follow-up", {
  # Cutting them at the last break would make them censorings there in the package's censoring model, Surv(Y, D == 0):
  # a block of tied censorings that moves the covariate coefficients and the inverse-censoring weights before t*.
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  ex <- list(seed = 5, credible_level = 0.95); pr <- list(n_boot = 2, n_grid = 4)
  f <- srec_surv_fixture()
  res <- engine_srec(f$ds, pr, list(), ex)
  expect_equal(res$survival$t_star, 6)
  expect_match(res$survival$t_star_source, "last time break")
  expect_true(f$n_over > 0)
  ref <- srec_surv_ref(f, ts = 6, ng = 4, B = 2)
  expect_equal(res$estimates$rmst_difference$estimate, unname(ref$est[["adapt"]]), tolerance = 1e-12)
  expect_equal(res$estimates$rmst_difference$se, unname(ref$se[["adapt"]]), tolerance = 1e-12)
})

test_that("survival SREC: times on a grid point stay on it after the change to units of t* (t* = 3.9, n_grid = 3)", {
  skip_if_not(srec_surv_ready(), SREC_SURV_SKIP)
  ex <- list(seed = 5, credible_level = 0.95); ts <- 3.9; ng <- 3L
  # the earliest time 1.3 is the first grid point t*/3, but 1.3 / 3.9 > 1/3 in floating point: without putting it on
  # the grid point the package's cumulative-hazard lookup fails; a death at 2.6 is on the second grid point
  expect_gt(1.3 / 3.9, 1 / 3); expect_false(2.6 / 3.9 == 2 / 3)
  f <- srec_surv_fixture(shift = 1.3, early = TRUE, early_at = 1.3, at = 2.6)
  expect_equal(min(c(f$rt$Y, f$ec$Y)), 1.3)
  k <- seq_len(ng) / ng; k[ng] <- 1
  expect_error(suppressWarnings(SelectiveIntegrative::srEC_Surv(transform(f$rt, Y = Y / ts), transform(f$ec, Y = Y / ts), k_grid = k,
               X.pred.R = c("X1", "X2"), X.pred.A = c("X1", "X2"), X.pred.c = c("X1", "X2"), X.pred.f = c("A", "X1", "X2"))),
               "subscript out of bounds")
  # resamples without the patient at 1.3 cannot be fitted on this grid (counted, as in the test above): 6 resamples
  res <- engine_srec(f$ds, list(n_boot = 6, n_grid = ng), list(t_star = ts), ex)
  ref <- srec_surv_ref(f, ts = ts, ng = ng, B = 2)
  expect_equal(res$estimates$rmst_difference$estimate, unname(ref$est[["adapt"]]), tolerance = 1e-12)
  expect_true(is.finite(res$estimates$rmst_difference$se))
})
