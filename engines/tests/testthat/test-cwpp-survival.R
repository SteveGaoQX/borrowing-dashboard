# B5: validate the existing RWD_survival function, not a replacement engine.
# Four saved runs: (1) weighted likelihood, (2) Box weights/calibration functions,
# (3) censoring and adaptive pipeline, (4) RMST. Conditional numerical correctness
# is distinct from paper reproduction, variant equivalence and OC calibration.
b5_repo <- normalizePath(file.path(root, ".."))
b5_lib <- file.path(b5_repo, "codebase", ".library")
if (dir.exists(b5_lib)) .libPaths(c(.libPaths(), b5_lib))
skip_if_not_installed("ks")
skip_if_not_installed("MASS")
skip_if_not_installed("survival")
b5_engine <- file.path(b5_repo, "codebase", "methods", "B5_case_weighted_pp", "code", "freq_ppp_repaired.R")
b5_folder <- file.path(b5_repo, "codebase", "methods", "B5_case_weighted_pp")
b5_harness <- new.env(parent = globalenv())
sys.source(file.path(b5_folder, "code", "reference_authors.R"), envir = b5_harness)
b5_authors <- b5_harness$b5_authors_references(file.path(b5_folder, "code", "supplement_2023-12-31"))
b5_evidence <- if (exists("b5_validation_collector", inherits = TRUE))
  get("b5_validation_collector", inherits = TRUE) else new.env(parent = emptyenv())
b5_evidence$rows <- list(); b5_evidence$outputs <- list()
b5_evidence$fixtures <- list()
b5_load <- function(text = NULL) {
  e <- new.env(parent = globalenv())
  if (is.null(text)) sys.source(b5_engine, envir = e) else {
    con <- textConnection(text); source(con, local = e); close(con)
  }
  e
}
b5_sut <- b5_load()
b5_check <- function(actual, expected, tolerance, run, case, quantity, reference, required = TRUE) {
  stopifnot(length(actual) == length(expected))
  difference <- abs(actual - expected)
  tolerances <- rep(tolerance, length.out = length(actual))
  # One assertion covers the entire vector; save its worst normalized component
  # and the number of values compared, keeping the evidence compact.
  bad <- which(!is.finite(difference))
  i <- if (length(bad)) bad[1] else which.max(difference / pmax(tolerances, .Machine$double.xmin))
  a <- unname(actual[i]); e <- unname(expected[i]); tol <- tolerances[i]
  name <- if (length(actual) == 1L) quantity else paste0(quantity, "[worst=", i, "]")
  passed <- all(is.finite(difference)) && all(difference <= tolerances)
  b5_evidence$rows[[length(b5_evidence$rows) + 1L]] <- data.frame(
    run = run, case = case, quantity = name, actual = a, expected = e,
    absolute_error = unname(difference[i]), absolute_tolerance = tol,
    values_compared = length(actual), required = required, passed = passed, reference = reference)
  if (required) expect_true(passed,
    info = sprintf("%s %s: actual %.15g reference %.15g error %.3g tolerance %.3g",
                   case, name, a, e, difference[i], tol))
}

# Synthetic fixtures only. The inverse cumulative hazard generates event times;
# independent exponential and administrative censoring determine observed times.
b5_fixture <- function(seed = 61001L, n_arm = 60L, external_shift = 0, external_censor = .10) {
  set.seed(seed)
  n <- n_arm * 3L; E <- rep(c(0, 0, 1), each = n_arm); Z <- rep(c(0, 1, 0), each = n_arm)
  x1 <- rnorm(n); x2 <- rbinom(n, 1, .5)
  multiplier <- exp(.25 * x1 - .2 * x2 + log(.7) * Z + external_shift * E)
  cumulative <- rexp(n); first <- .12 * multiplier * 5
  event_time <- ifelse(cumulative <= first, cumulative / (.12 * multiplier),
                       5 + (cumulative - first) / (.28 * multiplier))
  censor_time <- rexp(n, ifelse(E == 1, external_censor, .04))
  data.frame(E = E, Z = Z, x1 = x1, x2 = x2,
             time = pmin(event_time, censor_time, 12),
             event = as.integer(event_time <= censor_time & event_time <= 12))
}
# Independent record splitter: no survSplit, engine helper or model frame.
b5_split <- function(data, cuts) {
  boundaries <- sort(unique(c(0, cuts[cuts > 0], Inf)))
  rows <- list()
  for (i in seq_len(nrow(data))) for (k in seq_len(length(boundaries) - 1L)) {
    end <- min(data$time[i], boundaries[k + 1L]); start <- boundaries[k]
    if (end <= start) next
    final <- end == data$time[i]
    rows[[length(rows) + 1L]] <- data.frame(
      id = i, E = data$E[i], Z = data$Z[i], x1 = data$x1[i], x2 = data$x2[i],
      t0 = start, time = end, expo = end - start, physical_interval = k,
      event = as.integer(final && data$event[i] == 1),
      censor = as.integer(final && data$event[i] == 0))
  }
  do.call(rbind, rows)
}
b5_design <- function(rows) cbind(
  interval1 = as.numeric(rows$physical_interval == 1L),
  interval2 = as.numeric(rows$physical_interval == 2L), x1 = rows$x1, x2 = rows$x2, Z = rows$Z)
b5_optimize <- function(rows, weights) {
  X <- b5_design(rows); D <- rows$event; T <- rows$expo
  objective <- function(beta) sum(weights * (T * exp(drop(X %*% beta)) - D * drop(X %*% beta)))
  gradient <- function(beta) drop(crossprod(X, weights * (T * exp(drop(X %*% beta)) - D)))
  fit <- optim(c(log(.1), log(.2), 0, 0, 0), objective, gradient,
               method = "BFGS", control = list(reltol = 1e-13, maxit = 2000L))
  stopifnot(fit$convergence == 0L)
  mu <- T * exp(drop(X %*% fit$par))
  H <- crossprod(X, X * (weights * mu))
  list(beta = fit$par, covariance = solve(H), score = gradient(fit$par), objective = objective)
}
# Test-only interception captures actual GLM inputs and can replace only the weight
# stage to exercise downstream 0/fractional/1 limits. The adaptive implementation
# itself is unmodified. Initial parameter draws still occur in fixed-weight tests.
b5_run <- function(data, cuts = c(0, 5), raw_weight = NULL, fixed = FALSE,
                   seed = 71001L, sut = b5_load(), nsamp = 1L, nrep = 2048L) {
  cap <- new.env(parent = emptyenv()); cap$calls <- list()
  sut$glm <- function(formula, family, data, ...) {
    call <- match.call(); call[[1]] <- quote(stats::glm)
    fit <- eval(call, envir = parent.frame())
    cap$calls[[length(cap$calls) + 1L]] <- list(data = data, fit = fit)
    fit
  }
  if (!is.null(raw_weight)) {
    if (is.function(raw_weight)) sut$one_box_p <- raw_weight
    else sut$one_box_p <- function(row, ...) raw_weight
  }
  if (fixed) sut$g_c <- function(...) 1
  set.seed(seed)
  fit <- suppressMessages(sut$fit_adaptive_ph(data, cutpts = cuts, cov.names = c("x1", "x2"),
    nsamp_param = nsamp, nrep = nrep, p_star = if (fixed) 1 else 1.5,
    c_star = .5, q = 20, rmst_tau = 10, power_eta = .975))
  list(result = fit, calls = cap$calls)
}
b5_coefficients <- function(fit) {
  b <- coef(fit)
  intervals <- grep("^interval", names(b), value = TRUE)
  intervals <- intervals[order(as.integer(sub("^interval", "", intervals)))]
  unname(b[c(intervals, "x1", "x2", "Z")])
}

# Exact Box p for W=log(Y), Y~Exp(r). Z=rY~Exp(1) and f_W is z*exp(-z).
# Find the other equal-density root on the opposite side of its mode z=1.
b5_box_exact <- function(z) {
  if (abs(z - 1) < 1e-14) return(list(p = 1, lo = 1, hi = 1))
  level <- log(z) - z; f <- function(x) log(x) - x - level
  if (z < 1) {
    upper <- 2
    while (f(upper) > 0) upper <- upper * 2
    lo <- z; hi <- uniroot(f, c(1, upper), tol = 1e-12)$root
  } else {
    lo <- uniroot(f, c(1e-14, 1), tol = 1e-12)$root; hi <- z
  }
  list(p = -expm1(-lo) + exp(-hi), lo = lo, hi = hi)
}
b5_rmst_reference <- function(eta, hazards, cuts, tau) {
  bounds <- sort(unique(c(0, cuts[cuts > 0])))
  q <- function(u, e) {
    duration <- pmax(0, pmin(u, c(bounds[-1], Inf)) - bounds)
    exp(-sum(hazards * duration) * exp(e))
  }
  mean(vapply(eta, function(e) {
    br <- sort(unique(c(0, bounds[bounds < tau], tau)))
    sum(vapply(seq_len(length(br) - 1L), function(k)
      integrate(function(t) vapply(t, q, 0, e = e), br[k], br[k + 1L],
                rel.tol = 1e-10, abs.tol = 1e-11)$value, 0))
  }, 0))
}

test_that("CWPP run 1: person-interval likelihood and fixed-weight fits match independent references", {
  ds <- b5_fixture(); b5_evidence$fixtures$likelihood <- ds
  rows <- b5_split(ds, c(0, 5))
  # Raw participant likelihood equals the independently split event/exposure kernel.
  beta <- c(log(.12), log(.28), .25, -.2, log(.7))
  eta <- drop(b5_design(rows) %*% beta)
  split_log <- sum(rows$event * eta - rows$expo * exp(eta))
  individual <- sum(vapply(seq_len(nrow(ds)), function(i) {
    mult <- exp(.25 * ds$x1[i] - .2 * ds$x2[i] + log(.7) * ds$Z[i])
    h <- if (ds$time[i] <= 5) .12 else .28
    ds$event[i] * log(h * mult) - mult * (.12 * min(ds$time[i], 5) + .28 * max(0, ds$time[i] - 5))
  }, 0))
  b5_check(split_log, individual, 1e-10, 1, "split_likelihood", "log_kernel",
           "raw individual piecewise-exponential likelihood")
  for (w in c(0, .25, 1)) {
    id <- paste0("fixed_weight_", w)
    out <- b5_run(ds, raw_weight = w, fixed = TRUE)
    got <- out$result; actual_rows <- out$calls[[4]]$data
    b5_check(actual_rows$expo, rows$expo, 1e-12, 1, id, "exposure", "independent participant-interval splitter")
    b5_check(actual_rows$event, rows$event, 0, 1, id, "events", "only the terminal event belongs to an interval")
    weights <- ifelse(rows$E == 1, w, 1)
    b5_check(actual_rows$w_final, weights, 1e-15, 1, id, "row_weights", "trial weight 1, external fixed weight")
    ref <- b5_optimize(rows, weights)
    b5_check(b5_coefficients(got$fit), ref$beta, 1e-6, 1, id, "coefficients",
             "independent BFGS optimization of the raw weighted survival likelihood")
    b5_check(got$se, sqrt(ref$covariance[5, 5]), 1e-5, 1, id, "logHR_standard_error",
             "inverse analytic Hessian; 1e-5 allows default glm IRLS covariance precision")
    X <- b5_design(rows); score <- drop(crossprod(X, weights * (rows$expo * exp(drop(X %*% b5_coefficients(got$fit))) - rows$event)))
    b5_check(max(abs(score)), 0, 1e-5, 1, id, "score", "independent likelihood score at engine estimate")
    b5_check(log(c(got$ci_lower, got$ci_upper)), got$log_HR + c(-1, 1) * qnorm(.975) * got$se,
             1e-12, 1, id, "Wald_interval", "normal Wald construction")
    expect_identical(got$decision, unname(got$log_HR + qnorm(.975) * got$se < 0))
    # Official-source consistency is additional to the independent optimizer.
    author_rows <- actual_rows
    authors <- b5_authors$weighted_fit(author_rows, weights, c("x1", "x2"))
    b5_check(unname(coef(authors)["treat"]), got$log_HR, 1e-10, 1, id, "authors_logHR",
             "unchanged supplement formula2 and final weighted glm call")
    b5_evidence$outputs[[id]] <- list(run = 1, logHR = got$log_HR, se = got$se, HR = got$HR)
  }
})

test_that("CWPP run 2: Box log-time compatibility matches exact integration and authors' KDE statements", {
  z_values <- c(.05, .3, 1, 2, 5)
  lambda <- c(interval0 = log(.2), interval1 = log(.4), x1 = .25, x2 = -.2)
  theta <- c(interval0 = log(.1), interval1 = log(.05))
  for (k in 0:1) for (z in z_values) {
    id <- paste0("interval_", k, "_z_", z)
    rate_event <- exp(lambda[paste0("interval", k)] + .25 * .6 - .2)
    rate_censor <- exp(theta[paste0("interval", k)])
    observed <- z / (rate_event + rate_censor)
    row <- c(interval = as.character(k), expo = unname(observed), x1 = .6, x2 = 1)
    exact <- b5_box_exact(z)
    integrated <- integrate(dexp, 0, exact$lo, rel.tol = 1e-11)$value +
      integrate(dexp, exact$hi, Inf, rel.tol = 1e-11)$value
    b5_check(exact$p, integrated, 1e-9, 2, id, "exact_Box_p", "equal-density roots and independent exponential integration")
    n <- 65536L; seed <- 72000L + k
    set.seed(seed)
    actual <- b5_sut$one_box_p(row, lambda, theta, nrep = n, cov.names = c("x1", "x2"))
    b5_check(actual, exact$p, .03, 2, id, "KDE_Box_p",
             "accuracy diagnostic against ideal log-time Box p; retain all failed targets",
             required = FALSE)
    set.seed(seed)
    y <- pmin(rexp(n, rate_event), rexp(n, rate_censor))
    author <- b5_authors$box(y, observed)
    b5_check(actual, author, 1 / n, 2, id, "authors_KDE_Box_p", "verbatim published KDE/scoring statements with identical draws")
  }
})

test_that("CWPP run 2: shrinkage and discount match published expressions under explicit parameter mapping", {
  a <- c(0, .01, .2, .5, .7, .99, 1)
  for (p in c(1, 1.5, 3)) {
    b5_check(b5_sut$f_p(a, p), b5_authors$rotate3(a, p), 1e-15, 2,
             paste0("shrink_p_", p), "weights", "unchanged supplement rotate3 function")
  }
  for (t in c(0, .95, .99))
    b5_check(b5_sut$g_c(a, t / 2, 400), b5_authors$g(2 * a, t), 1e-14, 2,
             paste0("discount_t_", t), "discount", "g_c(A,t/2,400) equals authors g(2A,t)")
  b5_check(b5_sut$f_p(c(0, .5, 1), 3), c(0, .5, 1), 0, 2,
           "shrink_boundaries", "weights", "endpoints and symmetry center")
})

test_that("CWPP run 3: censoring likelihood counts terminal censoring rather than interval crossings", {
  ds <- b5_fixture(); rows <- b5_split(ds, c(0, 5))
  out <- b5_run(ds, raw_weight = .4)
  actual <- out$calls[[2]]$data; external <- rows$E == 1
  b5_check(sum(actual$censor), sum(ds$E == 1 & ds$event == 0), 0, 3,
           "terminal_censoring", "count", "raw observed terminal censoring indicators")
  b5_check(actual$censor, rows$censor[external], 0, 3,
           "terminal_censoring", "interval_indicators", "independent person-interval splitter")
  for (k in 1:2) {
    keep <- external & rows$physical_interval == k
    rate <- sum(rows$censor[keep]) / sum(rows$expo[keep])
    b5_check(unname(exp(coef(out$calls[[2]]$fit)[k])), rate, 1e-9, 3,
             paste0("censor_interval_", k), "hazard", "closed-form events/exposure censoring MLE")
  }
})

test_that("CWPP guard: an interval with no external censoring stops with a clear message", {
  # 11-29 review example: external dropout only after the first cut point. With censoring counted once per person the
  # censoring rate in interval 0 has no events; without the guard the draws overflow and ks::kde fails.
  ds <- b5_fixture(seed = 61009L, external_censor = .2)
  early <- ds$E == 1 & ds$event == 0 & ds$time < 5
  ds$event[early] <- 1L
  expect_gt(sum(ds$E == 1 & ds$event == 0), 5)                   # passes the existing "at least 5 censorings" check
  expect_error(b5_run(ds, seed = 73009L, nsamp = 1L, nrep = 256L),
               "External data have no censoring from time 0 to 5, an interval of the censoring model")
})

test_that("CWPP guard: external follow-up shorter than the trial's is fitted, not refused", {
  # The trial is followed to 12. Intervals that external follow-up never reaches need no censoring rate (Box p-values
  # are computed for external rows only), so the censoring model has only the intervals external follow-up reaches.
  # Case 1: external follow-up ends at 4.5, inside the first interval (0, 5]; case 2: it ends at 8 with cut points
  # 0, 3, 9, so it reaches the first two of three intervals.
  for (case in list(list(end = 4.5, cuts = c(0, 5), kept = 1L),
                    list(end = 8, cuts = c(0, 3, 9), kept = 1:2))) {
    ds <- b5_fixture(seed = 61010L)
    ext <- ds$E == 1
    ds$event[ext & ds$time > case$end] <- 0L
    ds$time[ext] <- pmin(ds$time[ext], case$end)
    expect_gt(max(ds$time[!ext]), max(case$cuts))
    out <- b5_run(ds, cuts = case$cuts, seed = 73010L, nsamp = 1L, nrep = 256L)
    got <- out$result
    expect_true(all(is.finite(got$a0_raw)))
    expect_true(is.finite(got$log_HR) && is.finite(got$se))
    cen_fit <- out$calls[[2]]$fit
    rows <- b5_split(ds, case$cuts); keep <- rows$E == 1
    rates <- vapply(seq_along(case$kept), function(k) {
      r <- keep & rows$physical_interval == k
      sum(rows$censor[r]) / sum(rows$expo[r])
    }, 0)
    expect_length(coef(cen_fit), length(case$kept))
    b5_check(unname(exp(coef(cen_fit))), rates, 1e-9, 3, paste0("short_external_followup_end_", case$end),
             "censor_hazard", "closed-form events/exposure censoring MLE")
  }
})

test_that("CWPP run 3: adaptive outputs match their conditional likelihood and reproduce with the same seed", {
  specs <- list(compatible = list(), shift = list(external_shift = log(2)),
                heavy_censoring = list(external_censor = .2))
  for (i in seq_along(specs)) {
    id <- names(specs)[i]
    ds <- do.call(b5_fixture, c(list(seed = 61000L + i), specs[[i]]))
    b5_evidence$fixtures[[id]] <- ds
    out <- b5_run(ds, seed = 73000L + i, nsamp = 2L, nrep = 2048L)
    got <- out$result; rows <- b5_split(ds, c(0, 5))
    expect_true(all(is.finite(got$a0_raw))); expect_true(all(got$a0_raw >= 0 & got$a0_raw <= 1))
    transformed <- .5 + sign(got$a0_raw - .5) * abs(2 * got$a0_raw - 1)^1.5 / 2
    expected_weights <- transformed * plogis(20 * (mean(got$a0_raw) - .5))
    b5_check(got$h_vec, expected_weights, 1e-14, 3, id, "final_weights",
             "independently evaluated existing in-house shrinkage/discount settings")
    weights <- rep(1, nrow(rows)); weights[rows$E == 1] <- got$h_vec
    ref <- b5_optimize(rows, weights)
    b5_check(b5_coefficients(got$fit), ref$beta, 1e-6, 3, id, "conditional_coefficients",
             "independent weighted-likelihood optimizer at the returned weights")
    b5_check(got$se, sqrt(ref$covariance[5, 5]), 1e-5, 3, id, "conditional_SE",
             "inverse analytic Hessian; 1e-5 allows default glm IRLS covariance precision")
    target <- ds[ds$E == 0, ]
    b <- b5_coefficients(got$fit)
    for (z in 0:1) {
      eta <- b[3] * target$x1 + b[4] * target$x2 + b[5] * z
      expected_rmst <- b5_rmst_reference(eta, exp(b[1:2]), c(0, 5), 10)
      actual_rmst <- if (z == 0) got$rmst$control else got$rmst$treat
      b5_check(actual_rmst, expected_rmst, 1e-8, 3, id, paste0("RMST_Z", z),
               "independent cumulative-hazard integration standardized over current trial")
    }
    repeat_fit <- b5_run(ds, seed = 73000L + i, nsamp = 2L, nrep = 2048L)$result
    expect_identical(got$a0_raw, repeat_fit$a0_raw)
    expect_identical(got$log_HR, repeat_fit$log_HR)
    b5_evidence$outputs[[id]] <- list(run = 3, HR = got$HR, logHR = got$log_HR, se = got$se,
      rmst = got$rmst, raw_weights = got$a0_raw, final_weights = got$h_vec,
      terminal_external_censors = sum(ds$E == 1 & ds$event == 0))
  }
})

test_that("CWPP run 4: RMST matches direct integration across interval conventions and time scales", {
  for (cuts in list(c(0, 5), 5)) for (first_index in 0:1) {
    hazards <- c(.1, .4)
    coefs <- setNames(log(hazards), paste0("interval", first_index + 0:1))
    for (tau in c(0, 2, 5, 10)) {
      eta <- c(-.5, 0, .7)
      actual <- b5_sut$calc_marginal_rmst(eta, coefs, cuts, tau)
      expected <- b5_rmst_reference(eta, hazards, cuts, tau)
      b5_check(actual, expected, 1e-8, 4,
        paste0("cuts_", paste(cuts, collapse = "_"), "_index_", first_index, "_tau_", tau),
        "RMST", "independent piecewise cumulative-hazard integration")
    }
  }
  b5_check(b5_sut$calc_marginal_rmst(0, c(interval0 = log(1e-12)), 0, 1e12),
           -expm1(-1) / 1e-12, 1e-3, 4, "small_hazard_long_time", "RMST",
           "exact exponential integral; small hazard alone does not justify a linear approximation")
  ordinary <- b5_sut$calc_marginal_rmst(0, c(interval0 = log(.1), interval1 = log(.4)), c(0, 5), 10)
  scaled <- b5_sut$calc_marginal_rmst(0, c(interval0 = log(.01), interval1 = log(.04)), c(0, 50), 100)
  b5_check(scaled, ordinary * 10, 1e-8, 4, "time_units", "RMST", "consistent time/hazard rescaling")
})

test_that("CWPP run 4: stable row-specific weights preserve results under record permutations", {
  ds <- b5_fixture(); frozen <- function(row, ...) plogis(as.numeric(row["x1"])) * .8 + .1
  first <- b5_run(ds, raw_weight = frozen)$result
  second <- b5_run(ds[rev(seq_len(nrow(ds))), ], raw_weight = frozen)$result
  b5_check(second$log_HR, first$log_HR, 1e-9, 4, "row_permutation", "logHR", "same deterministic subject weights, permuted rows")
  b5_check(unlist(second$rmst), unlist(first$rmst), 1e-8, 4, "row_permutation", "RMST", "same standardized current-trial population")
  expect_identical(names(formals(b5_sut$fit_adaptive_ph)),
    c("data", "cutpts", "cov.names", "treat.flag", "nsamp_param", "nrep", "c_star", "p_star", "q", "rmst_tau", "power_eta"))
})

b5_evidence$load <- b5_load
b5_evidence$run <- b5_run
b5_evidence$fixture <- b5_fixture
