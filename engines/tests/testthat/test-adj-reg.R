# ADJ_REG (28_engine_adjusted_regression.R) against independent implementations: closed-form least squares with a
# hand-written stratum-centred sandwich (continuous), a hand-written Newton-Raphson logistic fit with a numerical-
# derivative delta method (binary), the crude analysis, stats::glm on stacked records, and input rejection.
# bench_decisions() (81_benchmark_decisions.R) on constructed decision scores.

examples_dir <- normalizePath(file.path(root, "..", "examples", "datasets"))
adj_dataset <- function(name) {
  p <- file.path(examples_dir, name); ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
bin_ds <- function() adj_dataset("synthetic_pscl_imbalanced_v1.json")
cont_ds <- function() adj_dataset("synthetic_pscl_continuous_imbalanced_v1.json")
cont_estimand <- function() list(quantities = list("mean_control", "mean_treatment", "mean_difference"),
                                 treatment_prior = list(dist = "normal", mean = 0, sd = 700), control_vague_prior = list(dist = "normal", mean = 0, sd = 700))
adj_run <- function(ds, params, cont = FALSE, rules = NULL) {
  q <- if (cont) "mean_difference" else "risk_difference"
  rules <- rules %||% list(list(name = "sup", quantity = q, direction = "greater", threshold = 0, probability = 0.975))
  run_configuration(list(config = list(config_id = "adj", method_id = "ADJ_REG", params = params),
                         estimand = if (cont) cont_estimand() else example_estimand(), execution = example_execution(seed = 3, n_draws = 1000),
                         decision_rules = rules), ds)
}
records <- function(ds) read_participant_level(ds)
strata_of <- function(d) ifelse(d$source == "current", ifelse(d$arm == "treatment", "t", "c"), "e")
centred_ss <- function(c, g) { for (s in unique(g)) { i <- g == s; c[i] <- c[i] - mean(c[i]) }; sum(c^2) }

test_that("continuous trial-only = ANCOVA arm coefficient with the stratum-centred sandwich, written out by hand", {
  ds <- cont_ds(); d <- records(ds); d <- d[d$source == "current", ]
  X <- cbind(1, as.numeric(d$arm == "treatment"), as.matrix(d[c("x1", "x2", "x3", "x4")])); y <- d$outcome
  XtXi <- solve(crossprod(X)); b <- drop(XtXi %*% crossprod(X, y)); res <- y - drop(X %*% b)
  g <- strata_of(d)
  c_eff <- drop((X * res) %*% XtXi[, 2])                                 # h_j = arm coefficient for every j: no covariate term
  X0 <- X; X0[, 2] <- 0; h0 <- drop(X0 %*% b); n <- nrow(d)
  G0 <- colMeans(X0)
  c_ctl <- drop((X * res) %*% XtXi %*% G0) + (h0 - mean(h0)) / n
  r <- adj_run(ds, list(), cont = TRUE)
  expect_equal(r$status, "ok")
  e <- r$estimates
  expect_equal(e$mean_difference$estimate, unname(b[2]), tolerance = 1e-10)
  expect_equal(e$mean_difference$estimate, unname(stats::coef(stats::lm(outcome ~ I(arm == "treatment") + x1 + x2 + x3 + x4, d))[2]), tolerance = 1e-10)
  expect_equal(e$mean_difference$se, sqrt(centred_ss(c_eff, g)), tolerance = 1e-10)
  expect_equal(e$mean_control$estimate, mean(h0), tolerance = 1e-10)
  expect_equal(e$mean_control$se, sqrt(centred_ss(c_ctl, g)), tolerance = 1e-10)
  expect_equal(e$mean_difference$interval$type, "wald_confidence")
  fd <- r$frequentist_decisions[[1]]
  expect_equal(fd$p_value, stats::pnorm(unname(b[2]) / e$mean_difference$se, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(r$borrowing$weight$definition, "external_weight_fixed")
})

newton_logit <- function(X, y, w = rep(1, length(y)), off = 0) {
  b <- rep(0, ncol(X))
  for (it in 1:100) {
    mu <- stats::plogis(drop(X %*% b) + off)
    step <- solve(crossprod(X * (w * mu * (1 - mu)), X), crossprod(X, w * (y - mu)))
    b <- b + drop(step); if (max(abs(step)) < 1e-12) break
  }
  b
}
# independent g-computation: numerical gradient of the functional, sandwich from the Newton fit
gcomp_reference <- function(Xfit, yfit, wfit, gfit, Xcur0, Xcur1, gcur, off_fit = 0, off_cur = 0, which = "effect") {
  b <- newton_logit(Xfit, yfit, wfit, off_fit)
  f <- function(bb) {
    p0 <- mean(stats::plogis(drop(Xcur0 %*% bb) + off_cur)); p1 <- mean(stats::plogis(drop(Xcur1 %*% bb) + off_cur))
    switch(which, effect = p1 - p0, control = p0, treatment = p1)
  }
  G <- vapply(seq_along(b), function(k) { e <- rep(0, length(b)); e[k] <- 1e-6; (f(b + e) - f(b - e)) / 2e-6 }, numeric(1))
  mu <- stats::plogis(drop(Xfit %*% b) + off_fit)
  A <- crossprod(Xfit * (wfit * mu * (1 - mu)), Xfit)
  cfit <- drop((Xfit * (wfit * (yfit - mu))) %*% solve(A, G))
  hcur <- switch(which, effect = stats::plogis(drop(Xcur1 %*% b) + off_cur) - stats::plogis(drop(Xcur0 %*% b) + off_cur),
                 control = stats::plogis(drop(Xcur0 %*% b) + off_cur), treatment = stats::plogis(drop(Xcur1 %*% b) + off_cur))
  list(estimate = f(b), b = b, cfit = cfit, ccur = (hcur - mean(hcur)) / length(hcur))
}

test_that("binary g-computation equals a Newton-Raphson fit with a numerical-derivative delta method (trial only and full pooling)", {
  ds <- bin_ds(); d <- records(ds)
  cov <- as.matrix(d[c("x1", "x2", "x3", "x4")]); trt <- as.numeric(d$arm == "treatment"); cur <- d$source == "current"
  Xall <- cbind(1, trt, cov); X0 <- cbind(1, 0, cov); X1 <- cbind(1, 1, cov); g <- strata_of(d)
  for (a0 in c(0, 1, 0.4)) {
    use <- cur | a0 > 0; w <- ifelse(cur, 1, a0)
    r <- adj_run(ds, list(external_weight = a0))
    expect_equal(r$status, "ok")
    for (which in c("effect", "control", "treatment")) {
      ref <- gcomp_reference(Xall[use, ], d$outcome[use], w[use], g[use], X0[cur, ], X1[cur, ], g[cur], which = which)
      cc <- ref$cfit; cc[cur[use]] <- cc[cur[use]] + ref$ccur                 # current rows are the first n_cur of `use`
      q <- c(effect = "risk_difference", control = "p_control", treatment = "p_treatment")[[which]]
      expect_equal(r$estimates[[q]]$estimate, ref$estimate, tolerance = 1e-9, info = paste(a0, which))
      expect_equal(r$estimates[[q]]$se, sqrt(centred_ss(cc, g[use])), tolerance = 1e-6, info = paste(a0, which))
    }
    expect_equal(vapply(r$borrowing$conflict_diagnostics$coefficients, `[[`, numeric(1), "estimate"), unname(ref$b), tolerance = 1e-8)
    expect_equal(r$estimates$risk_difference$basis, if (a0 %in% c(0, 1)) "maximum_likelihood" else "weighted_likelihood")
  }
  # full pooling = the ordinary logistic regression on the stacked records (no study indicator)
  r1 <- adj_run(ds, list(external_weight = 1))
  fit <- stats::glm(outcome ~ I(arm == "treatment") + x1 + x2 + x3 + x4, stats::binomial(), d, control = stats::glm.control(epsilon = 1e-12))
  expect_equal(vapply(r1$borrowing$conflict_diagnostics$coefficients, `[[`, numeric(1), "estimate"), unname(stats::coef(fit)), tolerance = 1e-8)
})

test_that("unadjusted trial only is the crude difference with the unpooled Wald SE; external outcomes unused at weight 0", {
  ds <- bin_ds(); cc <- ds$current$control; ct <- ds$current$treatment
  r <- adj_run(ds, list(adjust = FALSE))
  p1 <- ct$x / ct$n; p0 <- cc$x / cc$n
  expect_equal(r$estimates$risk_difference$estimate, p1 - p0, tolerance = 1e-10)
  expect_equal(r$estimates$risk_difference$se, sqrt(p1 * (1 - p1) / ct$n + p0 * (1 - p0) / cc$n), tolerance = 1e-8)
  flip <- function(df) { df$outcome[df$source == "historical"] <- 1 - df$outcome[df$source == "historical"]; df }
  d <- records(ds); dir <- tempfile("adj"); dir.create(dir)
  utils::write.csv(flip(d), file.path(dir, "p.csv"), row.names = FALSE)
  ds2 <- ds; ds2$participant_level$path <- "p.csv"; h <- ds2$historical[[1]]; ds2$historical[[1]]$x <- h$n - h$x; attr(ds2, "base_dir") <- dir
  a <- adj_run(ds, list()); b <- adj_run(ds2, list())
  expect_equal(b$status, "ok")
  expect_identical(a$estimates, b$estimates)
  expect_false(identical(adj_run(ds, list(external_weight = 1))$estimates, adj_run(ds2, list(external_weight = 1))$estimates))
})

test_that("PS odds weights, known slopes and interactions equal their glm counterparts", {
  ds <- bin_ds(); d <- records(ds); cur <- d$source == "current"
  ps <- stats::fitted(stats::glm(cur ~ x1 + x2 + x3 + x4, stats::binomial(), cbind(d, cur = cur)))   # same default tolerance as the engine's PS fit
  o <- ps[!cur] / (1 - ps[!cur]); w <- rep(1, nrow(d)); w[!cur] <- 0.7 * o / mean(o)
  r <- adj_run(ds, list(external_weight = 0.7, ps_weight = "odds"))
  fit <- suppressWarnings(stats::glm(outcome ~ I(arm == "treatment") + x1 + x2 + x3 + x4, stats::quasibinomial(), d, weights = w, control = stats::glm.control(epsilon = 1e-12)))
  expect_equal(vapply(r$borrowing$conflict_diagnostics$coefficients, `[[`, numeric(1), "estimate"), unname(stats::coef(fit)), tolerance = 1e-8)
  expect_equal(r$borrowing$ps_diagnostics$weighting$kish_ess, sum(o)^2 / sum(o^2), tolerance = 1e-10)
  sl <- list(x1 = 0.6, x2 = -0.4, x3 = 0.5, x4 = 0.3)
  rk <- adj_run(ds, list(external_weight = 1, covariate_slopes = sl))
  off <- drop(as.matrix(d[c("x1", "x2", "x3", "x4")]) %*% unlist(sl))
  fk <- stats::glm(outcome ~ I(arm == "treatment") + offset(off), stats::binomial(), cbind(d, off = off), control = stats::glm.control(epsilon = 1e-12))
  expect_equal(vapply(rk$borrowing$conflict_diagnostics$coefficients, `[[`, numeric(1), "estimate"), unname(stats::coef(fk)), tolerance = 1e-8)
  dc <- d[cur, ]; ri <- adj_run(ds, list(interactions = list("x1")))
  fi <- stats::glm(outcome ~ trt + x1 + x2 + x3 + x4 + trt:x1, stats::binomial(), cbind(dc, trt = as.numeric(dc$arm == "treatment")), control = stats::glm.control(epsilon = 1e-12))
  p <- function(t) mean(stats::predict(fi, cbind(dc, trt = t), type = "response"))
  expect_equal(ri$estimates$risk_difference$estimate, p(1) - p(0), tolerance = 1e-9)
})

test_that("ADJ_REG refuses inconsistent settings with a clear message", {
  ds <- bin_ds()
  bad <- list(list(adjust = FALSE, covariate_slopes = list(x1 = 1, x2 = 1, x3 = 1, x4 = 1)), list(ps_weight = "odds"),
              list(external_weight = 1.5), list(covariate_slopes = list(x1 = 1)), list(interactions = list("x9")),
              list(adjust = FALSE, interactions = list("x1")), list(ps_weight = "logit", external_weight = 1))
  msg <- c("need adjust = TRUE", "needs external_weight > 0", "in \\[0, 1\\]", "one finite slope", "unknown covariate", "need adjust = TRUE", "'none' or 'odds'")
  for (i in seq_along(bad)) {
    r <- adj_run(ds, bad[[i]])
    expect_equal(r$status, "failed", info = i); expect_match(r$error, msg[i], info = i)
  }
  ds_agg <- ds; ds_agg$participant_level <- NULL
  expect_match(adj_run(ds_agg, list())$error, "participant-level")
  expect_match(run_configuration(list(config = list(config_id = "a", method_id = "ADJ_REG", params = list()), estimand = example_estimand(),
                                      execution = example_execution()), list(endpoint = list(type = "survival")))$status, "failed")
})

test_that("bench_decisions: both failure conventions and the paired every-replicate difference on constructed scores", {
  s <- c(0.99, 0.5, NA, 0.98, NA); ref <- c(0.99, 0.99, 0.2, NA, NA)
  b <- bench_decisions(s, ref, 0.975)
  expect_equal(b$decisions, 3); expect_equal(b$no_decision, 2)
  expect_equal(b$rejection_rate_defined, 2 / 3)
  expect_equal(b$rejection_rate_all_replicates, 2 / 5)
  expect_equal(b$rejection_rate_all_replicates_mc_se, sqrt(0.4 * 0.6 / 5))
  dd <- c(1, 0, 0, 1, 0) - c(1, 1, 0, 0, 0)
  expect_equal(b$rejection_diff_vs_reference_all_replicates, mean(dd)); expect_equal(b$rejection_diff_all_replicates_mc_se, stats::sd(dd) / sqrt(5))
  none <- bench_decisions(rep(NA_real_, 4), NULL, 0.975)
  expect_true(is.na(none$rejection_rate_defined)); expect_equal(none$rejection_rate_all_replicates, 0); expect_null(none$rejection_diff_vs_reference_all_replicates)
  expect_error(bench_decisions(numeric(0), NULL, 0.975), "no replicates")
  expect_error(bench_decisions(c(0.9, 0.99), c(0.9), 0.975), "one value per replicate")
})
