# Elastic prior on a survival endpoint, step version (ELASTIC_PRIOR 1.1): Jiang, Nie & Yuan (2023), Biometrics 79:49-60,
# Supporting Information Appendix E (model) and F (elastic function).
#   model        proportional hazards with a piecewise-constant baseline on the dataset's time breaks:
#                lambda(t | S) = theta_k exp(beta S) in interval k, S = 1 treatment, 0 control; HR = exp(beta)
#   control      theta_k ~ Gamma(kappa + g D_hk, upsilon + g E_hk): Gamma(kappa, upsilon) = hazard_prior (default Gamma(0.1, 0.1),
#                the appendix's example), D_hk, E_hk the historical events and exposure in interval k. The appendix
#                multiplies both Gamma parameters by g; with the step g in {0, 1} that is the historical posterior (g = 1)
#                or, at g = 0, the vague prior alone, which is what this prior is at either value of g.
#   HR           HR ~ Gamma(shape, rate) = hr_prior (default Gamma(0.01, 0.01)); the appendix gives no prior for beta, this
#                one is from Zhenyu's reproduction of the appendix (codebase/methods/A8_elastic_prior/code/survival_optimized.R)
#   T            max(n_c, n_h)^(-1/4) x |Z|, Z the log-rank statistic of the current control against the historical
#                controls, from the participant records (censored), follow-up cut at the last time break as everywhere on
#                this endpoint. The appendix says the standard log-rank statistic; |Z| and the chi-square Z^2 give the same g
#                after the quantile calibration.
#   g            1 when T <= t_q0, else 0. t_q0 is the q0 quantile of T when the current control agrees with the historical
#                one and the historical records are held fixed (the paper's calibration, Appendix F): 20,000 simulated
#                current control arms of n_c patients, event times from the historical piecewise-exponential hazard
#                estimates (events / exposure per interval), censoring times drawn from the Kaplan-Meier estimate of the
#                current control's own censoring (beyond its longest follow-up: censored there). q0 has no default.
#   posterior    exact, without MCMC: beta's marginal posterior is one-dimensional and log-concave (the control hazards are
#                conjugate given beta), drawn on a grid by inverse CDF (log_hr_gamma_quadrature, 25_survival.R); then
#                theta_k | beta ~ Gamma(kappa + g D_hk + d_ck + d_tk, upsilon + g E_hk + E_ck + exp(beta) E_tk) and the
#                treatment hazards theta_k exp(beta). RMST and survival at t* come from the same draws.
# Not here: the logistic g, several historical studies, covariates. A historical study given as interval summaries only
# cannot be used (T needs its records).

ELASTIC_SURV_NSIM <- 20000L

# Log-rank Z of group 1 (current control) against group 0 (historical controls), observed minus expected events of group 1
# over the square root of the hypergeometric variance; 0 when there is no event or no variance (attribute "variance" 0:
# the two groups were never both at risk at an event time, so the statistic says nothing).
elastic_logrank_z <- function(t1, e1, t0, e0) {
  tt <- c(t1, t0); ee <- c(e1, e0); g1 <- c(rep(TRUE, length(t1)), rep(FALSE, length(t0)))
  u <- sort(unique(tt[ee == 1]))
  if (!length(u)) return(structure(0, variance = 0))
  so <- sort(tt); s1 <- sort(t1)
  # all counts as doubles: their products overflow R's integers in large trials
  Y <- as.numeric(length(tt) - findInterval(u, so, left.open = TRUE))     # at risk: time >= u
  Y1 <- as.numeric(length(t1) - findInterval(u, s1, left.open = TRUE))
  d <- as.numeric(tabulate(match(tt[ee == 1], u), length(u))); d1 <- as.numeric(tabulate(match(tt[ee == 1 & g1], u), length(u)))
  ex <- Y1 * d / Y
  oe <- sum(d1 - ex)
  if (abs(oe) <= 1e-10 * sum(d1 + ex)) oe <- 0     # zero in exact arithmetic, left over from rounding the fractions
  v <- sum(ifelse(Y > 1, Y1 * (Y - Y1) * d * (Y - d) / (Y^2 * (Y - 1)), 0))
  if (!(v > 0)) return(structure(0, variance = 0))
  structure(oe / sqrt(v), variance = v)
}

# rounded to 12 significant digits, so that values equal in exact arithmetic but apart by rounding (the observed and a
# simulated arm with the same counts) compare as equal against the threshold
elastic_T_survival <- function(t1, e1, t0, e0) { z <- elastic_logrank_z(t1, e1, t0, e0)
  structure(signif(max(length(t1), length(t0))^(-1 / 4) * abs(as.numeric(z)), 12), variance = attr(z, "variance")) }

# Event times from a piecewise-constant hazard lam on breaks b (inverse cumulative hazard); Inf beyond the last break.
elastic_rpwe <- function(n, lam, b) {
  H <- c(0, cumsum(lam * diff(b)))
  u <- stats::rexp(n)
  k <- findInterval(u, H, left.open = TRUE)                    # interval in which the cumulative hazard reaches u
  out <- rep(Inf, n); inside <- k >= 1 & k < length(H)
  out[inside] <- b[k[inside]] + (u[inside] - H[k[inside]]) / lam[k[inside]]
  out
}

# The current control's censoring distribution: Kaplan-Meier with censoring as the event. At a time with both an event and
# a censoring the event comes first (as in the simulation, an event at the censoring time is observed), so the patients
# with an event at that time are no longer at risk of censoring there. Returns the support and probabilities; the mass
# left after the last censoring time sits at the arm's longest follow-up, so no simulated patient is followed longer than
# anyone in the arm.
elastic_censoring_dist <- function(t, e) {
  tm <- sort(unique(t[e == 0]))
  risk <- vapply(tm, function(c) sum(t > c) + sum(t == c & e == 0), 0)
  cens <- vapply(tm, function(c) sum(t == c & e == 0), 0)
  s <- cumprod(1 - cens / risk)
  p <- -diff(c(1, s))
  list(time = c(tm, max(t)), prob = pmax(c(p, 1 - sum(p)), 0))
}

# The q0 quantile of T when the current control agrees with the historical one (historical records fixed).
elastic_threshold_survival <- function(h, cc, b, q0, nsim = ELASTIC_SURV_NSIM) {
  last <- tail(b, 1)
  K <- length(b) - 1L
  r <- tabulate(findInterval(h$time[h$event == 1], b, left.open = TRUE, rightmost.closed = TRUE), K)
  E <- vapply(seq_len(K), function(k) sum(pmax(0, pmin(h$time, b[k + 1]) - b[k])), 0)
  lam <- ifelse(E > 0, r / E, 0)
  cd <- elastic_censoring_dist(cc$time, cc$event)
  nc <- length(cc$time)
  Ts <- vapply(seq_len(nsim), function(i) {
    x <- elastic_rpwe(nc, lam, b)
    cz <- cd$time[sample.int(length(cd$time), nc, replace = TRUE, prob = cd$prob)]
    tt <- pmin(x, cz, last); ev <- as.integer(x <= pmin(cz, last))
    elastic_T_survival(tt, ev, h$time, h$event)
  }, numeric(1))
  thr <- unname(stats::quantile(Ts, q0, type = 1))          # the smallest simulated t with P(T <= t) >= q0
  list(threshold = thr, sims = Ts, hazard = lam)
}

# The records of the historical study and the current control, follow-up cut at the last break; the event counts per
# interval must agree with the dataset's summaries (the Python gate checks every number, this is the engine's own check).
elastic_surv_records <- function(dataset) {
  hist <- dataset$historical[[1]]
  if (!identical(hist$format, "participant_level"))
    stop(sprintf("ELASTIC_PRIOR on a survival endpoint needs the historical study's participant records (format participant_level) for the log-rank statistic; study %s has interval summaries only", hist$study_id), call. = FALSE)
  cols <- dataset$participant_level$columns
  df <- read_participant_level(dataset)
  miss <- setdiff(c(cols$source, cols$arm, cols$time, cols$event), names(df))
  if (length(miss)) stop(sprintf("participant_level: missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  src <- df[[cols$source]]; arm <- df[[cols$arm]]
  tm <- suppressWarnings(as.numeric(df[[cols$time]])); ev <- suppressWarnings(as.numeric(df[[cols$event]]))
  if (anyNA(tm) || any(tm < 0) || anyNA(ev) || !all(ev %in% c(0, 1)))
    stop("participant_level: time must be numeric and >= 0, event 0 or 1, with no missing values", call. = FALSE)
  # times equal up to rounding (e.g. 0.3 and 0.30000000000000004) become one time, as survival::survdiff treats them
  tm <- as.numeric(survival::aeqSurv(survival::Surv(tm, ev))[, 1])
  if (any(src == "historical" & arm != "control")) stop("participant_level: historical rows must be control arm", call. = FALSE)
  hmask <- src == "historical"
  if (!is.null(cols$study)) hmask <- hmask & as.character(df[[cols$study]]) == as.character(hist$study_id)
  b <- surv_breaks(dataset); last <- tail(b, 1)
  cut <- function(m) list(time = pmin(tm[m], last), event = as.integer(ev[m] == 1 & tm[m] <= last))
  out <- list(h = cut(hmask), cc = cut(src == "current" & arm == "control"))
  # events per interval exactly, exposure per interval to 1e-6 relative and n where given, as survival.records_issues
  agree <- function(rec, s, label) {
    K <- length(b) - 1L
    got <- tabulate(findInterval(rec$time[rec$event == 1], b, left.open = TRUE, rightmost.closed = TRUE), K)
    if (!length(rec$time) || !identical(as.numeric(got), as.numeric(unlist(s$interval_events))))
      stop(sprintf("participant_level: the %s records give events %s per interval but the dataset says %s", label,
                   paste(got, collapse = ","), paste(unlist(s$interval_events), collapse = ",")), call. = FALSE)
    ex <- vapply(seq_len(K), function(k) sum(pmax(0, pmin(rec$time, b[k + 1]) - b[k])), 0); want <- as.numeric(unlist(s$interval_exposure))
    if (length(want) != K || any(abs(ex - want) > 1e-6 * pmax(abs(ex), abs(want))))
      stop(sprintf("participant_level: the %s records give exposure %s per interval but the dataset says %s", label,
                   paste(signif(ex, 7), collapse = ","), paste(want, collapse = ",")), call. = FALSE)
    if (!is.null(s$n) && length(rec$time) != as.numeric(s$n))
      stop(sprintf("participant_level: the %s has %d records but the dataset says n = %s", label, length(rec$time), format(s$n)), call. = FALSE)
  }
  agree(out$h, hist, sprintf("historical study %s", hist$study_id))
  agree(out$cc, dataset$current$control, "current control")
  if (!(sum(out$h$time) > 0)) stop(sprintf("ELASTIC_PRIOR: historical study %s has no follow-up (total exposure 0), so there is nothing to borrow", hist$study_id), call. = FALSE)
  out
}

engine_elastic_survival <- function(dataset, params, estimand, execution, rules = list()) {
  q0 <- params$q0
  if (is.null(q0)) stop("ELASTIC_PRIOR requires q0 (the quantile of T under agreement that sets the borrowing threshold); it has no default", call. = FALSE)
  q0 <- as.numeric(q0)
  if (length(q0) != 1 || !is.finite(q0) || q0 <= 0 || q0 >= 1) stop("q0 must be a number strictly between 0 and 1", call. = FALSE)
  if (!identical(params$engine %||% "analytic", "analytic")) stop("ELASTIC_PRIOR has only the analytic engine", call. = FALSE)
  H <- length(dataset$historical %||% list())
  if (H != 1) stop(sprintf("ELASTIC_PRIOR uses exactly one historical study (the step version of the paper's single-study prior); this dataset has %d", H), call. = FALSE)
  vague <- need_gamma_prior(params$hazard_prior %||% list(dist = "gamma", shape = 0.1, rate = 0.1), "params.hazard_prior")
  hrp <- need_gamma_prior(params$hr_prior %||% list(dist = "gamma", shape = 0.01, rate = 0.01), "params.hr_prior")
  rec <- elastic_surv_records(dataset)
  b <- surv_breaks(dataset)

  set.seed(execution$seed)
  stat <- elastic_T_survival(rec$cc$time, rec$cc$event, rec$h$time, rec$h$event)
  th <- elastic_threshold_survival(rec$h, rec$cc, b, q0)
  thr <- th$threshold
  g <- as.numeric(as.numeric(stat) <= thr)

  hs <- hist_surv(dataset)
  pr <- pp_fixed_gamma_prior(hs, g, vague)                     # Gamma(kappa + g D_hk, upsilon + g E_hk)
  cc <- arm_surv(dataset$current$control); tt <- arm_surv(dataset$current$treatment)
  nd <- execution$n_draws
  set.seed(execution$seed)
  q <- log_hr_gamma_quadrature(pr$shape, pr$rate, cc, tt, list(dist = "gamma_hr", shape = hrp$shape, rate = hrp$rate), nd)
  K <- hs$K
  hr <- exp(q$draws)
  # log hazards (rloggamma, 39_engine_sam_survival.R: no underflow to 0 at small shapes), so that decisions near the
  # edges of the support can be made on the log scale
  log_lc <- matrix(rloggamma(nd * K, rep(pr$shape + cc$r + tt$r, each = nd), rep(pr$rate + cc$E, each = nd) + outer(hr, tt$E)), nd, K)
  log_lt <- log_lc + q$draws
  Lc <- exp(log_lc); Lt <- exp(log_lt)
  # beta's draws always make the treatment hazards; its summary only when the plan asks for log_hr
  want_hr <- wants_log_hr(estimand, rules)
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, treatment_hazards = Lt,
                           log_hr = if (want_hr) c(q, list(basis = "quadrature")))
  # Rules whose draws can round: RMST difference against 0 is decided by the hazard ratio (under proportional hazards
  # RMST_t > RMST_c exactly when beta < 0); one arm's survival or RMST as discount_arm_rule decides it (exact outside the
  # support, on the log scale where the value rounds to its upper end).
  for (j in seq_along(rules)) {
    r <- rules[[j]]; qn <- as.character(r$quantity)
    if (identical(qn, "rmst_difference") && isTRUE(r$threshold == 0)) {
      hit <- if (identical(r$direction, "greater")) q$draws < 0 else q$draws > 0
      p <- mean(hit)
      out$decision_probabilities[[j]] <- decision_entry(r, p, "monte_carlo", draws_probability_se(hit, p))
    } else if (qn %in% c("survival_treatment", "survival_control", "rmst_treatment", "rmst_control")) {
      top <- if (startsWith(qn, "rmst_")) out$survival$t_star else 1
      if (r$threshold >= top || r$threshold <= 0) {
        out$decision_probabilities[[j]] <- decision_entry(r, as.numeric(identical(r$direction, "less") == (r$threshold >= top)), "exact")
      } else {
        hit <- discount_arm_rule(if (endsWith(qn, "_treatment")) log_lt else log_lc, qn, r$threshold, r$direction, out$survival$t_star, b)
        p <- mean(hit)
        out$decision_probabilities[[j]] <- decision_entry(r, p, "monte_carlo", draws_probability_se(hit, p))
      }
    }
  }
  if (want_hr) out$survival$log_hr <- list(computed = TRUE, label = "marginal",
                              definition = "log hazard ratio beta (no covariates) of the method's own proportional-hazards model (Appendix E): treatment hazard = control hazard x exp(beta) in every interval; RMST and survival at t* come from the same draws",
                              prior = list(dist = "gamma", on = "hazard ratio exp(beta)", shape = hrp$shape, rate = hrp$rate))
  note <- sprintf("step elastic function: T = %.4g %s t_q0 = %.4g (q0 = %g) -> g = %d (%s)", stat, if (g == 1) "<=" else ">", thr, q0, g,
                  if (g == 1) "the whole historical posterior" else "the vague prior alone")
  out$borrowing <- list(
    prior_ess = list(list(value = sum(pr$shape), definition = "gamma_shape_events",
                          note = "effective number of events of the control prior: the sum over intervals of the Gamma shapes (= the ELIR ENE of a Gamma prior on the hazard, one event = unit information on the log hazard)")),
    weight = list(value = g, definition = "elastic_g", note = note),
    prior_description = sprintf("elastic prior (step): %s; control hazard of each of %d intervals ~ Gamma(%g + g D_hk, %g + g E_hk); hazard ratio ~ Gamma(%g, %g); proportional hazards",
                                note, K, vague$shape, vague$rate, hrp$shape, hrp$rate),
    control_prior_mixture = lapply(seq_len(K), function(k) list(weight = 1, shape = pr$shape[k], rate = pr$rate[k], interval = k, component = "elastic_prior")),
    survival_ene = list(posterior = pr$shape + cc$r, reference = vague$shape + cc$r,
                        reference_label = "no borrowing: the vague hazard prior and the current control data (closed form)"),
    conflict_diagnostics = list(
      statistic = as.numeric(stat), statistic_definition = "max(n_c, n_h)^(-1/4) x |log-rank Z| of the current control against the historical controls (participant records, follow-up cut at the last time break)",
      threshold = thr, threshold_definition = sprintf("t_q0 = the q0 quantile of T over %d simulated current control arms that agree with the historical one (event times from the historical piecewise-exponential hazard estimates, censoring from the Kaplan-Meier estimate of the current control's censoring), historical records fixed; seed %s", ELASTIC_SURV_NSIM, format(execution$seed)),
      share_of_agreeing_trials_at_or_below = mean(th$sims <= as.numeric(stat)),
      q0 = q0, g = g, historical_sample_size = length(rec$h$time), historical_events = sum(rec$h$event),
      difference = sprintf("historical events / exposure %.4g vs current control %.4g (whole follow-up)", sum(hs$r) / sum(hs$E), sum(cc$r) / sum(cc$E))))
  # the comparison block here, so that its no-borrowing end is this method's vague prior, not the plan's (90_run.R keeps it)
  out$borrowing$comparison <- comparison_block_survival(c(out$borrowing, list(vague_prior = list(dist = "gamma", shape = vague$shape, rate = vague$rate))),
                                                        dataset, estimand, execution)
  if (identical(attr(stat, "variance"), 0))
    out$warnings <- c(out$warnings, "the log-rank statistic of the current against the historical controls has zero variance, so it carries no information: T = 0 and the historical data are borrowed in full whatever q0")
  if (sum(tt$r) == 0) out$warnings <- c(out$warnings, "the treatment arm has no events: the hazard ratio rests on its prior and the treatment follow-up alone, so it is sensitive to hr_prior")
  out$engine <- engine_meta("analytic", "borrowengines", "engine_elastic_survival (step elastic function, Jiang, Nie & Yuan 2023 Appendix E-F; exact quadrature for the hazard ratio)")
  out
}
