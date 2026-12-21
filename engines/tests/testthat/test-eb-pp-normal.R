test_that("continuous EB_PP passes the reviewed 81-point grid through the dispatcher", {
  repo <- normalizePath(file.path(engines_root(), ".."))
  checker <- file.path(repo, "codebase/methods/A3a_eb_pp/runs/continuous_closed_form/check.R")
  saved_output <- Sys.getenv("A3A_ACCEPTANCE_OUTPUT", "")
  output <- if (nzchar(saved_output)) saved_output else tempfile("eb-normal-")
  if (!nzchar(saved_output)) on.exit(unlink(output, recursive = TRUE), add = TRUE)
  log <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(checker), shQuote(repo), shQuote(output)), stdout = TRUE, stderr = TRUE)
  expect_null(attr(log, "status"), info = paste(log, collapse = "\n"))
  expect_true(file.exists(file.path(output, "grid_results.csv")))
})


test_that("continuous EB_PP has the full-pooling anchor and weak-borrowing limit", {
  agreement <- eb_pp_normal_closed_form(.4, .4, sqrt(.1), sqrt(.02))
  expect_equal(agreement$delta, 1)
  expect_equal(agreement$mean, .4, tolerance = 1e-12)
  expect_equal(agreement$variance, 1/60, tolerance = 1e-12)
  conflict <- eb_pp_normal_closed_form(.4, 1e6, sqrt(.1), sqrt(.02))
  expect_lt(conflict$delta, 1e-12)
  expect_equal(conflict$mean, 1e6, tolerance = 1e-12)
  expect_equal(conflict$variance, .02, tolerance = 1e-12)
})


test_that("continuous EB_PP with several studies is Gravestock & Held (2019) Pooled: one delta, studies combined by precision", {
  # independent check: the normalized power prior prod_h N(m_h | mu, se_h^2)^delta (flat initial prior) built on a grid,
  # its marginal likelihood of the current control mean, and delta maximised numerically
  m <- c(10, 11, 9.5); se <- c(4, 5, 3.5) / sqrt(c(100, 80, 60)); yc <- 10.9; sec <- 4.2 / sqrt(30)
  marg <- function(d) {
    lp <- function(mu) rowSums(sapply(seq_along(m), function(h) d * dnorm(m[h], mu, se[h], log = TRUE)))
    mu <- seq(min(m) - 30, max(m) + 30, length.out = 60001); w <- exp(lp(mu) - max(lp(mu)))
    sum(w * dnorm(yc, mu, sec)) / sum(w)
  }
  grid_delta <- optimize(function(d) -log(marg(d)), c(1e-6, 1), tol = 1e-10)$minimum
  hist <- lapply(seq_along(m), function(h) list(study_id = paste0("H", h), arm = "control", n = c(100, 80, 60)[h], mean = m[h], sd = c(4, 5, 3.5)[h]))
  ds <- cont_dataset(hist = hist, ctl = list(n = 30, mean = yc, sd = 4.2))
  r <- run_configuration(cont_env("EB_PP"), ds)
  expect_identical(r$status, "ok")
  delta <- r$borrowing$weight$value
  expect_lt(delta, 1)                                                   # this case is in the discounting branch
  expect_equal(delta, grid_delta, tolerance = 1e-5)
  # the same as one study with the precision-weighted mean and SE
  w <- 1 / se^2; pm <- sum(w * m) / sum(w); pse <- 1 / sqrt(sum(w))
  one <- eb_pp_normal_closed_form(pm, yc, pse, sec)
  expect_equal(delta, one$delta, tolerance = 1e-12)
  expect_equal(r$estimates$mean_control$mean, one$mean, tolerance = 1e-10)
  expect_equal(r$estimates$mean_control$sd^2, one$variance, tolerance = 1e-10)
  cd <- r$borrowing$conflict_diagnostics
  expect_equal(cd$pooled_historical_mean, pm, tolerance = 1e-12)
  expect_equal(sum(vapply(cd$historical_by_study, `[[`, 0, "precision_weight")), 1, tolerance = 1e-12)
  expect_equal(r$borrowing$comparison$historical_n_total, 240)
  expect_match(r$borrowing$prior_description, "Pooled")
  # one study: unchanged (no pooling diagnostics)
  r1 <- run_configuration(cont_env("EB_PP"), cont_dataset(hist = hist[1], ctl = list(n = 30, mean = yc, sd = 4.2)))
  expect_equal(r1$borrowing$weight$value, eb_pp_normal_closed_form(m[1], yc, se[1], sec)$delta, tolerance = 1e-12)
  expect_null(r1$borrowing$conflict_diagnostics$historical_by_study)
})
