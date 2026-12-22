# ELASTIC_PRIOR 1.1 on a survival endpoint (42_engine_elastic_survival.R). References are independent of the engine's
# helpers: survival::survdiff for the log-rank statistic, a separately written simulation for the threshold, numerical
# integration over the hazard ratio for the posterior.

# Records of a current trial (treatment, control) and one historical control study from piecewise-exponential hazards
# with uniform censoring, written to a CSV next to the dataset; the summaries are computed from the records.
es_records_dataset <- function(seed = 3, n = c(trt = 60, ctl = 40, hist = 80), lam_c = c(.05, .08, .06), hr = .7, hist_ratio = 1,
                               breaks = c(0, 4, 8, 14), cens_max = 20, hist_format = "participant_level", two_studies = FALSE) {
  set.seed(seed)
  sim <- function(m, lam) {
    t <- vapply(seq_len(m), function(i) { s <- 0; for (k in seq_along(lam)) { x <- rexp(1, lam[k]); w <- breaks[k + 1] - breaks[k]
      if (x < w) return(s + x); s <- s + w }; Inf }, 0)
    cz <- runif(m, 6, cens_max)
    data.frame(time = pmin(t, cz), event = as.integer(t <= cz))
  }
  parts <- list(cbind(source = "current", arm = "treatment", study = "current", sim(n[["trt"]], lam_c * hr)),
                cbind(source = "current", arm = "control", study = "current", sim(n[["ctl"]], lam_c)),
                cbind(source = "historical", arm = "control", study = "H1", sim(n[["hist"]], lam_c * hist_ratio)))
  if (two_studies) parts <- c(parts, list(cbind(source = "historical", arm = "control", study = "H2", sim(30, lam_c))))
  df <- do.call(rbind, parts); df$id <- seq_len(nrow(df))
  dir <- tempfile("es"); dir.create(dir)
  utils::write.csv(df[c("id", "source", "arm", "study", "time", "event")], file.path(dir, "p.csv"), row.names = FALSE)
  last <- tail(breaks, 1)
  summ <- function(m) {
    t <- pmin(df$time[m], last); e <- df$event[m] == 1 & df$time[m] <= last
    list(r = tabulate(findInterval(t[e], breaks, left.open = TRUE, rightmost.closed = TRUE), length(breaks) - 1),
         E = vapply(seq_len(length(breaks) - 1), function(k) sum(pmax(0, pmin(t, breaks[k + 1]) - breaks[k])), 0),
         n = sum(m), mf = max(df$time[m]))
  }
  arm <- function(s) list(n = s$n, events = sum(s$r), max_followup = s$mf, interval_events = as.list(s$r), interval_exposure = as.list(s$E))
  hs <- lapply(c("H1", if (two_studies) "H2"), function(id) { s <- summ(df$study == id)
    list(study_id = id, arm = "control", format = hist_format, n = s$n, interval_events = as.list(s$r), interval_exposure = as.list(s$E)) })
  ds <- list(schema_version = "0.1", dataset_id = "elastic_surv_test",
             endpoint = list(type = "survival", name = "OS", direction = "higher_is_better", time_unit = "months", time_breaks = as.list(breaks)),
             design = list(arms = 2, randomized = TRUE),
             current = list(treatment = arm(summ(df$source == "current" & df$arm == "treatment")), control = arm(summ(df$source == "current" & df$arm == "control"))),
             historical = hs,
             participant_level = list(path = "p.csv", columns = list(id = "id", source = "source", arm = "arm", study = "study", time = "time", event = "event")),
             provenance = list(source = "synthetic", created_at = "2026-12-21"))
  attr(ds, "base_dir") <- dir
  ds
}
es_exec <- list(seed = 7, n_draws = 20000, credible_level = 0.95)

test_that("the log-rank Z is survival::survdiff's, with its sign, ties and censoring; T scales |Z| by max(n_c, n_h)^(-1/4)", {
  set.seed(1)
  for (i in 1:5) {
    t1 <- round(rexp(37, .1), 1); e1 <- rbinom(37, 1, .7); t0 <- round(rexp(61, .07), 1); e0 <- rbinom(61, 1, .8)
    z <- elastic_logrank_z(t1, e1, t0, e0)
    sd <- survival::survdiff(survival::Surv(c(t1, t0), c(e1, e0)) ~ rep(1:0, c(37, 61)))
    expect_equal(as.numeric(z)^2, sd$chisq, tolerance = 1e-10)
    expect_equal(sign(as.numeric(z)), unname(sign(sd$obs[2] - sd$exp[2])))      # group "1" is the second level
    expect_equal(as.numeric(elastic_T_survival(t1, e1, t0, e0)), 61^(-1 / 4) * abs(as.numeric(z)), tolerance = 1e-11)
  }
  expect_equal(as.numeric(elastic_logrank_z(c(1, 2), c(0, 0), c(3, 4), c(0, 0))), 0)
  # censored before the first event of the other group: no information, flagged by a zero variance
  expect_identical(attr(elastic_logrank_z(c(1, 2), c(0, 0), c(3, 4), c(1, 1)), "variance"), 0)
  # equal in exact arithmetic (Z^2 = 0.8 both), apart by rounding before T is rounded: compare as equal
  h <- list(t = c(.5, 1, 1, 1, 1), e = c(1, 0, 0, 0, 0))
  expect_identical(as.numeric(elastic_T_survival(c(.5, .5, 1, 1), c(1, 1, 0, 0), h$t, h$e)),
                   as.numeric(elastic_T_survival(c(1, 1, 1, 1), c(0, 0, 0, 0), h$t, h$e)))
  # an observed-minus-expected of exactly 0 (1 - 3/9 - 2/3) is 0, not a rounding residual
  expect_identical(as.numeric(elastic_logrank_z(c(1, 1, 3), c(1, 0, 0), c(2, 2, 2, 2, 3, 3), c(0, 0, 0, 0, 1, 1))), 0)
  # large tied trials: the variance's products exceed R's integers
  t1 <- rep(1:5, each = 200); t0 <- rep(1:5, each = 300); e1 <- rep(c(1, 0), 500); e0 <- rep(c(1, 1, 0), 500)
  sd <- survival::survdiff(survival::Surv(c(t1, t0), c(e1, e0)) ~ rep(1:0, c(1000, 1500)))
  expect_equal(as.numeric(elastic_logrank_z(t1, e1, t0, e0))^2, sd$chisq, tolerance = 1e-10)
})

test_that("the censoring distribution is the Kaplan-Meier of the censoring times, the rest at the longest follow-up", {
  t <- c(2, 3, 3, 5, 7, 8, 10); e <- c(1, 0, 1, 0, 1, 0, 1)
  cd <- elastic_censoring_dist(t, e)
  expect_equal(sum(cd$prob), 1)
  # by hand, events before censorings at a tie: at 3 the event leaves first, so 5 at risk and 1 censored
  expect_equal(cd$time, c(3, 5, 8, 10))
  expect_equal(1 - cumsum(cd$prob)[1:3], cumprod(c(4 / 5, 3 / 4, 1 / 2)), tolerance = 1e-12)
  tie <- elastic_censoring_dist(c(1, 1, 2), c(1, 0, 0))
  expect_equal(tie$prob[1], 1 / 2)
})

test_that("the threshold is the q0 quantile of T under agreement: a separately written simulation agrees within simulation error", {
  ds <- es_records_dataset()
  rec <- elastic_surv_records(ds); b <- unlist(ds$endpoint$time_breaks)
  set.seed(5); th <- elastic_threshold_survival(rec$h, rec$cc, b, 0.9)
  expect_gte(mean(th$sims <= th$threshold), 0.9); expect_lt(mean(th$sims < th$threshold), 0.9)
  # independent: interval-by-interval exponentials at the historical events / exposure, censoring resampled from the
  # current control's censoring Kaplan-Meier with survfit's own quantiles, survdiff for the statistic
  r <- unlist(ds$historical[[1]]$interval_events); E <- unlist(ds$historical[[1]]$interval_exposure); lam <- r / E
  km <- survival::survfit(survival::Surv(rec$cc$time, 1 - rec$cc$event) ~ 1)
  set.seed(99)
  ref <- vapply(1:4000, function(i) {
    x <- vapply(seq_along(rec$cc$time), function(j) { s <- 0; for (k in seq_along(lam)) { y <- rexp(1, lam[k]); w <- b[k + 1] - b[k]
      if (y < w) return(s + y); s <- s + w }; Inf }, 0)
    u <- runif(length(x)); cz <- vapply(u, function(v) { k <- which(km$surv <= 1 - v & km$n.event > 0); if (length(k)) km$time[k[1]] else max(rec$cc$time) }, 0)
    tt <- pmin(x, cz, 14); ev <- as.integer(x <= pmin(cz, 14))
    sdf <- survival::survdiff(survival::Surv(c(tt, rec$h$time), c(ev, rec$h$event)) ~ rep(1:0, c(length(tt), length(rec$h$time))))
    max(length(tt), length(rec$h$time))^(-1 / 4) * sqrt(sdf$chisq)
  }, 0)
  # P(T <= engine threshold) under the reference simulation is 0.9 within about 4 binomial SEs of 4000 draws
  expect_lt(abs(mean(ref <= th$threshold) - 0.9), 4 * sqrt(.09 / 4000) + 0.003)
})

test_that("the posterior is exact: the hazard ratio by numerical integration, the control hazards by their conditional Gamma", {
  ds <- es_records_dataset()
  res <- engine_elastic_survival(ds, list(q0 = 0.95), surv_estimand(), es_exec)
  g <- res$borrowing$weight$value
  expect_true(g %in% c(0, 1))
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control); tt <- arm_surv(ds$current$treatment)
  a <- 0.1 + g * hs$r[1, ]; bb <- 0.1 + g * hs$E[1, ]
  expect_equal(vapply(res$borrowing$control_prior_mixture, `[[`, 0, "shape"), a)
  ck <- a + cc$r + tt$r
  # posterior of HR: Gamma(0.01, 0.01) prior x PH likelihood with the control hazards integrated out
  kern <- function(h) exp(vapply(h, function(x) (0.01 - 1 + sum(tt$r)) * log(x) - 0.01 * x - sum(ck * log(bb + cc$E + x * tt$E)), 0) - 100)
  Z <- stats::integrate(kern, 0, Inf, rel.tol = 1e-10)$value
  m_log <- stats::integrate(function(h) log(h) * kern(h), 0, Inf, rel.tol = 1e-10)$value / Z
  expect_equal(res$estimates$log_hr$mean, m_log, tolerance = 1e-6)
  p_less <- stats::integrate(kern, 0, 1, rel.tol = 1e-10)$value / Z
  # control hazard of interval 1: E[theta_1] = E_HR[ck_1 / (bb_1 + E_c1 + HR E_t1)]
  e_theta1 <- stats::integrate(function(h) ck[1] / (bb[1] + cc$E[1] + h * tt$E[1]) * kern(h), 0, Inf, rel.tol = 1e-10)$value / Z
  set.seed(es_exec$seed)
  q <- log_hr_gamma_quadrature(a, bb, cc, tt, list(dist = "gamma_hr", shape = 0.01, rate = 0.01), es_exec$n_draws)
  expect_equal(mean(q$draws < 0), p_less, tolerance = 4 * sqrt(p_less * (1 - p_less) / es_exec$n_draws))
  expect_equal(q$quantile(p_less), 0, tolerance = 1e-4)
  L1 <- rgamma(es_exec$n_draws, ck[1], bb[1] + cc$E[1] + exp(q$draws) * tt$E[1])
  expect_equal(mean(L1), e_theta1, tolerance = 4 * sd(L1) / sqrt(es_exec$n_draws) / e_theta1)
  expect_equal(res$survival$log_hr$label, "marginal")
  # the engine's own hazard draws: survival of each arm at t* against its integral over the hazard ratio's posterior,
  # given HR the control hazards are independent Gammas, so E[S_c(t)] = prod_k (R_k / (R_k + d_k))^c_k with
  # R_k = rate_k + E_ck + HR E_tk, and S_t(t) uses HR d_k in place of d_k
  t <- res$survival$t_star; dk <- interval_overlap(t, unlist(ds$endpoint$time_breaks))
  es <- function(h, trt) vapply(h, function(x) { R <- bb + cc$E + x * tt$E; prod((R / (R + (if (trt) x else 1) * dk))^ck) }, 0)
  for (trt in c(FALSE, TRUE)) {
    want <- stats::integrate(function(h) es(h, trt) * kern(h), 0, Inf, rel.tol = 1e-10)$value / Z
    got <- res$estimates[[if (trt) "survival_treatment" else "survival_control"]]
    expect_equal(got$mean, want, tolerance = 4 * got$sd / sqrt(es_exec$n_draws) / want)
  }
  expect_true(all(c("rmst_difference", "survival_control", "log_hr") %in% names(res$estimates)))
  # log_hr only when the plan asks for it; the RMST draws do not change
  no_hr <- engine_elastic_survival(ds, list(q0 = 0.95), surv_estimand(log_hr = FALSE), es_exec)
  expect_false("log_hr" %in% names(no_hr$estimates)); expect_false(no_hr$survival$log_hr$computed)
  expect_identical(no_hr$estimates$rmst_difference, res$estimates$rmst_difference)
})

test_that("g follows T against the threshold: agreeing data borrow, a 3-fold historical hazard does not; a larger q0 has a larger threshold", {
  same <- es_records_dataset(seed = 11, n = c(trt = 60, ctl = 60, hist = 120))
  far <- es_records_dataset(seed = 11, n = c(trt = 60, ctl = 60, hist = 120), hist_ratio = 3)
  r_same <- engine_elastic_survival(same, list(q0 = 0.95), surv_estimand(), es_exec)
  r_far <- engine_elastic_survival(far, list(q0 = 0.95), surv_estimand(), es_exec)
  d <- r_same$borrowing$conflict_diagnostics
  expect_equal(d$g, as.numeric(d$statistic <= d$threshold)); expect_equal(d$g, 1)
  expect_equal(r_far$borrowing$conflict_diagnostics$g, 0)
  expect_equal(r_far$borrowing$prior_ess[[1]]$value, 0.3)          # the vague prior alone: 3 intervals x 0.1
  thr <- vapply(c(.5, .8, .95), function(q) engine_elastic_survival(same, list(q0 = q), surv_estimand(), es_exec)$borrowing$conflict_diagnostics$threshold, 0)
  expect_true(all(diff(thr) > 0))
  # the same seed gives the same threshold and draws
  again <- engine_elastic_survival(same, list(q0 = 0.95), surv_estimand(), es_exec)
  expect_identical(again$estimates, r_same$estimates)
})

test_that("ELASTIC_PRIOR survival refuses interval summaries, several studies, a missing q0 and records that disagree", {
  expect_error(engine_elastic_survival(es_records_dataset(hist_format = "interval_summary"), list(q0 = .9), surv_estimand(), es_exec), "participant records")
  expect_error(engine_elastic_survival(es_records_dataset(two_studies = TRUE), list(q0 = .9), surv_estimand(), es_exec), "exactly one historical study")
  expect_error(engine_elastic_survival(es_records_dataset(), list(), surv_estimand(), es_exec), "requires q0")
  bad <- es_records_dataset(); bad$historical[[1]]$interval_events[[1]] <- bad$historical[[1]]$interval_events[[1]] + 1
  expect_error(engine_elastic_survival(bad, list(q0 = .9), surv_estimand(), es_exec), "records give events")
  bad <- es_records_dataset(); bad$current$control$interval_exposure[[2]] <- bad$current$control$interval_exposure[[2]] * 1.01
  expect_error(engine_elastic_survival(bad, list(q0 = .9), surv_estimand(), es_exec), "records give exposure")
  bad <- es_records_dataset(); bad$historical[[1]]$n <- bad$historical[[1]]$n + 1
  expect_error(engine_elastic_survival(bad, list(q0 = .9), surv_estimand(), es_exec), "records but the dataset says n")
  # times equal up to rounding are one time, as survdiff has them: a current control censored 2 ulps after a historical
  # event (within the same interval), written with all 17 digits
  near <- es_records_dataset(); f <- file.path(attr(near, "base_dir"), "p.csv"); df <- utils::read.csv(f)
  h_t <- df$time[df$source == "historical" & df$event == 1 & df$time > 4.5 & df$time < 7.5][1]
  k <- which(df$source == "current" & df$arm == "control" & df$event == 0 & df$time > 4 & df$time < 8)[1]
  df$time[k] <- h_t * (1 + 2 * .Machine$double.eps)
  ct <- pmin(df$time[df$source == "current" & df$arm == "control"], 14)
  near$current$control$interval_exposure <- as.list(vapply(1:3, function(j) sum(pmax(0, pmin(ct, c(4, 8, 14)[j]) - c(0, 4, 8)[j])), 0))
  df$time <- sprintf("%.17g", df$time); utils::write.csv(df, f, row.names = FALSE)
  rec <- elastic_surv_records(near)
  expect_true(any(rec$cc$time[rec$cc$event == 0] == h_t))
  # historical rows of a treatment arm are never borrowed as controls
  bad <- es_records_dataset(); f <- file.path(attr(bad, "base_dir"), "p.csv"); df <- utils::read.csv(f)
  df$arm[df$source == "historical"][1] <- "treatment"; utils::write.csv(df, f, row.names = FALSE)
  expect_error(engine_elastic_survival(bad, list(q0 = .9), surv_estimand(), es_exec), "historical rows must be control arm")
})

test_that("ELASTIC_PRIOR runs on survival through the dispatcher, with the comparison block", {
  ds <- es_records_dataset()
  env <- surv_env("ELASTIC_PRIOR", list(q0 = 0.9), rules = list(list(name = "hr_below_1", quantity = "log_hr", direction = "less", threshold = 0, prob_threshold = 0.975)))
  env$execution$n_draws <- 20000
  out <- run_configuration(env, ds)
  expect_identical(out$status, "ok")
  cmp <- out$borrowing$comparison
  # the no-borrowing end is the method's own vague prior Gamma(0.1, 0.1) per interval, so g = 0 borrows nothing
  expect_equal(cmp$vague_prior_ess_elir, 0.3); expect_equal(cmp$full_pooling_ess_elir, 0.3 + sum(unlist(ds$historical[[1]]$interval_events)))
  g <- out$borrowing$weight$value
  expect_equal(cmp$borrowed_fraction, g, tolerance = 1e-12)
  expect_gt(out$decision_probabilities[[1]]$posterior_probability, 0.5)
})

test_that("RMST against 0 is decided by the hazard ratio and one arm's survival at the edge of its support exactly, also with no events", {
  ds <- es_records_dataset(lam_c = c(1e-4, 1e-4, 1e-4), n = c(trt = 30, ctl = 30, hist = 40))
  expect_equal(sum(unlist(ds$current$treatment$interval_events)) + sum(unlist(ds$current$control$interval_events)), 0)
  rules <- list(list(name = "rd", quantity = "rmst_difference", direction = "greater", threshold = 0, prob_threshold = .9),
                list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0, prob_threshold = .9),
                list(name = "st", quantity = "survival_treatment", direction = "less", threshold = 1, prob_threshold = .9),
                list(name = "rt", quantity = "rmst_treatment", direction = "less", threshold = 0.999999 * 14, prob_threshold = .9))
  res <- engine_elastic_survival(ds, list(q0 = 0.9), surv_estimand(t_star = 14), es_exec, rules)
  p <- vapply(res$decision_probabilities, `[[`, 0, "posterior_probability")
  expect_equal(p[1], p[2], tolerance = 4 * sqrt(.25 / es_exec$n_draws))   # the same event, from two kinds of draws
  expect_equal(p[3], 1); expect_identical(res$decision_probabilities[[3]]$basis, "exact")
  expect_true(p[4] > 0 && p[4] < 1); expect_identical(res$decision_probabilities[[4]]$basis, "monte_carlo")
  expect_true(any(grepl("no events: the hazard ratio rests on its prior and the treatment follow-up", res$warnings)))
})

test_that("the hazard ratio's posterior is resolved also with a very flat prior and no treatment events", {
  cc <- list(r = 0, E = 50); tt <- list(r = 0, E = 50)
  # Gamma(1e-6, 1e-6): a uniform grid put the 0.9999 quantile at +35; the integral puts it near -103
  expect_lt(log_hr_gamma_quadrature(10.1, 50, cc, tt, list(dist = "gamma_hr", shape = 1e-6, rate = 1e-6), 1000)$quantile(.9999), -50)
  # the default and a much flatter prior, no treatment events: quantiles of log HR against integrate() in short pieces
  for (sh in c(.01, 1e-4)) {
    q <- log_hr_gamma_quadrature(10.1, 50, cc, tt, list(dist = "gamma_hr", shape = sh, rate = sh), 1000)
    lp <- function(b) sh * b - sh * exp(b) - 10.1 * log(100 + exp(b) * 50)
    f <- function(b) exp(lp(b) - lp(log(sh * 100 / (10.1 * 50))))
    cut <- c(seq(q$grid[1], 0, length.out = 4001), seq(0.01, q$grid[2], length.out = 200))
    piece <- vapply(seq_len(length(cut) - 1), function(i) stats::integrate(f, cut[i], cut[i + 1], rel.tol = 1e-10)$value, 0)
    cdf <- cumsum(piece) / sum(piece)
    for (p in c(.1, .5, .9, .999)) {
      x <- q$quantile(p); i <- findInterval(x, cut)
      ref <- (sum(piece[seq_len(i - 1)]) + stats::integrate(f, cut[i], x, rel.tol = 1e-10)$value) / sum(piece)
      expect_equal(ref, p, tolerance = 1e-3, info = paste(sh, p))
    }
  }
})

test_that("a log-rank comparison without information is flagged", {
  ds <- es_records_dataset(lam_c = c(1e-4, 1e-4, 1e-4), n = c(trt = 30, ctl = 30, hist = 40))
  res <- engine_elastic_survival(ds, list(q0 = 0.9), surv_estimand(), es_exec)
  expect_true(any(grepl("zero variance", res$warnings))); expect_equal(res$borrowing$weight$value, 1)
})
