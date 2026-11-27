#!/usr/bin/env Rscript
# Reproduce A3a survival reference checks and OC studies. Default: 5000 replicates/scenario.
# Rscript codebase/methods/A3a_eb_pp/run_validation.R --reps 5000 --draws 2048
args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else as.integer(args[i+1]) }
reps <- arg("--reps", 5000L); nd <- arg("--draws", 2048L)
if (!is.finite(reps) || reps < 1 || !is.finite(nd) || nd < 256) stop("reps >= 1 and draws >= 256 required")
this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]), winslash = "/")
method_dir <- dirname(this); repo <- normalizePath(file.path(method_dir, "..", "..", ".."), winslash = "/")
root <- file.path(repo, "engines")
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE", BORROWENGINES_ROOT = root)
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
if (!requireNamespace("testthat", quietly = TRUE)) stop("install testthat first")
tests <- testthat::test_dir(file.path(root, "tests", "testthat"), filter = "eb-pp-survival", reporter = "summary")
tab <- as.data.frame(tests)
if (any(tab$failed > 0 | tab$error)) stop("reference checks failed; no validation status will be written")
versions <- list(R = R.version.string, testthat = as.character(packageVersion("testthat")), jsonlite = as.character(packageVersion("jsonlite")))
seed <- 20261107L
write_run <- function(number, purpose, inputs, expected, actual, params = list()) {
  path <- file.path(Sys.getenv("A3A_VALIDATION_OUT", unset = file.path(method_dir, "runs")), as.character(number)); dir.create(path, recursive = TRUE, showWarnings = FALSE)
  write <- function(x, name) jsonlite::write_json(x, file.path(path, name), auto_unbox = TRUE, pretty = TRUE, na = "null", digits = 12)
  write(inputs, "input.json"); write(c(list(seed = seed, versions = versions), params), "params.json")
  write(expected, "expected.json"); write(actual, "actual.json"); writeLines(as.character(seed), file.path(path, "seed"))
  writeLines(c(paste0("# A3a: ", purpose), "", paste("Generated:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    "", "Reproduce from the repository root:", "",
    paste0("    Rscript codebase/methods/A3a_eb_pp/run_validation.R --reps ", reps, " --draws ", nd), "",
    if (!is.null(actual$tests)) paste("Passed reference assertions:", sum(actual$tests$passed)),
    if (!is.null(actual$upstream_failed_cases)) paste("Upstream audit failures:", actual$upstream_failed_cases,
      "of", actual$upstream_cases, "; validation applies to the stable local implementation."),
    if (!is.null(actual$summary)) paste("OC status:", actual$status, "; scenarios:", nrow(actual$summary)/3,
      "; replicates per scenario:", reps, "; methods: EB, NO_BORROW, FULL_POOL."),
    "",
    "Reference tests must pass before outputs are saved. OC results describe performance; they do not certify nominal type I error control.",
    "", "See input.json, params.json, expected.json and actual.json for scope, versions, tolerances and numerical evidence."),
    file.path(path, "CHECK.md"))
  capture.output(sessionInfo(), file = file.path(path, "sessionInfo.txt"))
  path
}

p7 <- write_run(7, "survival reference validation", list(model = "Gamma-PWE", weight_modes = c("combined", "pooled")),
  list(log_marginal_tolerance = 1e-8, optimum_objective_tolerance = 1e-7,
       reference = "direct raw likelihood integration, independent optimizer, exact Gamma survival/RMST moments and log-HR integration"),
  list(status = "validated in-house survival extension", tests = tab[grepl("survival", tab$file), c("test", "nb", "failed", "error", "skipped", "passed")]))
if ("--reference-only" %in% args) quit(status = 0)

summarize <- function(rows) {
  if (any(!is.finite(rows$estimate)) || any(!is.finite(rows$discount)) ||
      any(rows$discount < 0 | rows$discount > 1) || anyNA(rows$reject) || anyNA(rows$cover))
    stop("OC validation failed: nonfinite results, invalid powers or missing decisions")
  groups <- split(rows, interaction(rows$scenario, rows$method, drop = TRUE))
  do.call(rbind, lapply(groups, function(d) {
    n <- nrow(d); err <- d$estimate-d$truth; reject <- mean(d$reject); cover <- mean(d$cover)
    data.frame(scenario = d$scenario[1], method = d$method[1], reps = n,
      bias = mean(err), bias_mc_se = sd(err)/sqrt(n), rmse = sqrt(mean(err^2)),
      coverage = cover, coverage_mc_se = sqrt(cover*(1-cover)/n),
      rejection = reject, rejection_mc_se = sqrt(reject*(1-reject)/n), mean_discount = mean(d$discount))
  }))
}
# Single-interval survival OC has exact posterior superiority probabilities.
# Independent right censoring plus administrative censoring at tau.
tau <- 10; prior <- list(shape = 1, rate = 10)
surv_spec <- expand.grid(hist_ratio = c(1, .5, 2), treatment_hr = c(1, .65))
surv_spec$histories <- 1L
surv_spec <- rbind(surv_spec, data.frame(hist_ratio = 2, treatment_hr = c(1, .65), histories = 2L))
sample_arm <- function(n, hazard, censor_rate = .05) {
  event <- rexp(n, hazard); censor <- rexp(n, censor_rate)
  c(events = sum(event <= censor & event <= tau), exposure = sum(pmin(event, censor, tau)))
}
mean_rmst <- function(A, B) {
  if (abs(A-1) < 1e-8) B*log1p(tau/B) else B*expm1((1-A)*log1p(tau/B))/(1-A)
}
draw_rmst <- function(lam) -expm1(-lam*tau)/lam
surv_rows <- list(); at <- 0L
for (s in seq_len(nrow(surv_spec))) {
  q <- surv_spec[s, ]; set.seed(seed+100+s)
  datasets <- lapply(seq_len(reps), function(i) {
    rates <- if (q$histories == 1) .1*q$hist_ratio else c(.1, .1*q$hist_ratio)
    h <- vapply(rates, function(rate) sample_arm(120, rate), numeric(2))
    list(h = h, cc = sample_arm(60, .1), tt = sample_arm(60, .1*q$treatment_hr))
  })
  truth <- -expm1(-.1*q$treatment_hr*tau)/(.1*q$treatment_hr) - (-expm1(-.1*tau)/.1)
  for (i in seq_len(reps)) {
    ds <- datasets[[i]]; hs <- list(H = q$histories, K = 1L,
      r = matrix(ds$h[1, ], ncol = 1), E = matrix(ds$h[2, ], ncol = 1))
    cc <- list(r = unname(ds$cc[1]), E = unname(ds$cc[2]))
    fit <- eb_pp_survival_fit(hs, cc, prior)
    for (name in c("EB", "NO_BORROW", "FULL_POOL")) {
      d <- switch(name, EB = fit$delta, NO_BORROW = rep(0, hs$H), FULL_POOL = rep(1, hs$H))
      A <- 1+sum(d*hs$r)+cc$r; B <- 10+sum(d*hs$E)+cc$E
      At <- 1+ds$tt[1]; Bt <- 10+ds$tt[2]
      probability <- pbeta(Bt/(B+Bt), At, A) # exact P(lambda_t < lambda_c)
      estimate <- mean_rmst(At, Bt)-mean_rmst(A, B)
      set.seed(seed+100000*s+i)
      diff <- draw_rmst(rgamma(nd, At, rate = Bt))-draw_rmst(rgamma(nd, A, rate = B))
      ci <- quantile(diff, c(.025, .975), names = FALSE)
      at <- at+1L
      surv_rows[[at]] <- data.frame(scenario = s, replicate = i, method = name, truth = truth,
        estimate = estimate, discount = mean(d), reject = probability > .975, cover = ci[1] <= truth && ci[2] >= truth)
    }
    if (i %% 1000 == 0) { cat(sprintf("Survival scenario %d: %d/%d\n", s, i, reps)); flush.console() }
  }
}
surv_rows <- do.call(rbind, surv_rows); surv_summary <- summarize(surv_rows)
p8 <- write_run(8, "survival operating characteristics", surv_spec,
  list(estimand = "RMST(treatment)-RMST(control) at 10", truth = "analytic exponential RMST difference",
       acceptance = "finite estimates and 5000 or more replicates for the full run; OC are reported without assuming nominal error control"),
  list(status = if (reps >= 5000) "completed" else "pilot", summary = surv_summary),
  list(replicates = reps, posterior_interval_draws = nd, n_historical_per_study = 120, n_control = 60, n_treatment = 60,
       control_hazard = .1, gamma_shape = 1, gamma_rate = 10, censoring_rate = .05, followup = tau,
       decision_threshold = .975, credible_level = .95, history = "redrawn each replicate",
       inference = "RMST posterior means and superiority probabilities exact; credible intervals use seeded Gamma draws"))
write.csv(surv_summary, file.path(p8, "summary.csv"), row.names = FALSE)
saveRDS(surv_rows, file.path(p8, "replicates.rds"), compress = "xz")
cat("A3a validation evidence saved in runs/7 and runs/8\n")
