# Survival endpoint (docs/design/SURVIVAL_ENDPOINT.md): piecewise-exponential (PWE) hazards on the dataset's time breaks
# 0 = b_0 < b_1 < ... < b_K, each arm and historical study summarised by its events r_k and exposure E_k per interval
# (b_{k-1}, b_k] (follow-up beyond b_K is censored at b_K). The control hazards are borrowed by the method; the treatment
# hazards get the plan's treatment_prior Gamma(shape, rate) in every interval and the current treatment data only.
# Primary estimand: the RMST difference at t* (treatment minus control), with the control and treatment RMST and survival
# at t*; all of them are computed per draw of the hazards. Secondary: the marginal log hazard ratio (no covariates) of a
# proportional-hazards working model, computed only when the plan asks for log_hr.

is_survival <- function(dataset) identical(endpoint_type(dataset), "survival")
surv_breaks <- function(dataset) as.numeric(unlist(dataset$endpoint$time_breaks))

arm_surv <- function(arm) list(n = as.numeric(arm$n), events = as.numeric(arm$events), max_followup = as.numeric(arm$max_followup),
                               r = as.numeric(unlist(arm$interval_events)), E = as.numeric(unlist(arm$interval_exposure)))

# Historical studies as H x K matrices of events and exposure.
hist_surv <- function(dataset) {
  h <- dataset$historical %||% list()
  K <- length(surv_breaks(dataset)) - 1L
  r <- matrix(0, length(h), K); E <- matrix(0, length(h), K)
  for (i in seq_along(h)) { r[i, ] <- as.numeric(unlist(h[[i]]$interval_events)); E[i, ] <- as.numeric(unlist(h[[i]]$interval_exposure)) }
  list(H = length(h), K = K, r = r, E = E, id = vapply(h, function(s) as.character(s$study_id), character(1)))
}

need_gamma_prior <- function(p, label) {
  if (is.null(p) || !identical(p$dist, "gamma"))
    stop(sprintf("%s must be a gamma prior {dist: gamma, shape, rate} on each interval hazard for a survival endpoint", label), call. = FALSE)
  a <- as.numeric(p$shape); b <- as.numeric(p$rate)
  if (!is.finite(a) || a <= 0 || !is.finite(b) || b <= 0) stop(sprintf("%s: shape and rate must be > 0", label), call. = FALSE)
  list(shape = a, rate = b)
}

# t*: the plan's estimand.t_star, or by default the smaller of the two current arms' maximum follow-up, capped at the last
# time break.
survival_t_star <- function(dataset, estimand) {
  last <- tail(surv_breaks(dataset), 1)
  ts <- estimand$t_star
  if (!is.null(ts)) {
    ts <- as.numeric(ts)
    if (!is.finite(ts) || ts <= 0 || ts > last) stop(sprintf("estimand.t_star must lie in (0, %g], the last time break", last), call. = FALSE)
    return(list(value = ts, source = "plan (estimand.t_star)"))
  }
  mf <- min(arm_surv(dataset$current$treatment)$max_followup, arm_surv(dataset$current$control)$max_followup)
  if (!is.finite(mf) || mf <= 0) stop("current arms need max_followup > 0 for the default t*", call. = FALSE)
  if (mf < last) list(value = mf, source = "default: the smaller of the two current arms' maximum follow-up")
  else list(value = last, source = "default: the last time break (both current arms are followed beyond it)")
}

# Time each interval contributes up to t: d_k(t) = max(0, min(t, b_k) - b_{k-1}).
interval_overlap <- function(t, b) pmax(0, pmin(t, b[-1]) - b[-length(b)])

# Survival S(t) and RMST(t) = int_0^t S(u) du for every row of a draws x K hazard matrix L. With M (draws x N, a
# covariate model's hazard multipliers exp(x_i' gamma) of N participants, draw by draw), the average over the N
# participants of S_i(t) and RMST_i(t), patient i's hazards being L x M[, i] (worked through in blocks of columns).
surv_at <- function(L, t, b, M = NULL) {
  H <- as.numeric(L %*% interval_overlap(t, b))
  if (is.null(M)) return(exp(-H))
  acc <- numeric(length(H))
  for (j in split(seq_len(ncol(M)), ceiling(seq_len(ncol(M)) / 200))) acc <- acc + rowSums(exp(-H * M[, j, drop = FALSE]))
  acc / ncol(M)
}
rmst_at <- function(L, t, b, M = NULL) {
  if (!is.null(M)) return(Reduce(`+`, lapply(seq_len(ncol(M)), function(i) rmst_at(L * M[, i], t, b))) / ncol(M))
  d <- interval_overlap(t, b); K <- length(d)
  x <- sweep(L, 2, d, `*`)
  H <- x; if (K > 1) for (k in 2:K) H[, k] <- H[, k - 1] + x[, k]
  H0 <- cbind(0, H[, -K, drop = FALSE])                                   # cumulative hazard at b_{k-1}
  piece <- ifelse(x < 1e-10, rep(d, each = nrow(L)) * (1 - x / 2), -expm1(-x) / pmax(L, .Machine$double.xmin))
  as.numeric(rowSums(exp(-H0) * piece))
}

# Effective sample size of draws stacked chain by chain (coda spectral estimate); independent draws when chains is NULL.
# NA when the spectral estimate fails (the Monte Carlo SE is then left out rather than computed as if the draws were independent).
survival_ess <- function(x, chains = NULL) {
  if (is.null(chains)) return(length(x))
  if (chains < 1 || !requireNamespace("coda", quietly = TRUE)) return(NA_real_)
  per <- length(x) %/% chains
  e <- tryCatch(sum(coda::effectiveSize(coda::mcmc.list(lapply(seq_len(chains), function(i) coda::mcmc(x[(i - 1) * per + seq_len(per)]))))),
                error = function(e) NA_real_)
  if (is.finite(e) && e > 0) min(e, length(x)) else NA_real_
}

rgamma_matrix <- function(nd, shape, rate) {
  K <- length(shape)
  matrix(rgamma(nd * K, shape = rep(shape, each = nd), rate = rep(rate, each = nd)), nd, K)
}

# Does the plan ask for the log hazard ratio (as a quantity or in a decision rule)?
wants_log_hr <- function(estimand, rules)
  "log_hr" %in% unlist(estimand$quantities) || any(vapply(rules, function(r) identical(r$quantity, "log_hr"), logical(1)))

log_hr_prior <- function(estimand) {
  p <- estimand$log_hr_prior %||% list(dist = "normal", mean = 0, sd = 10)
  need_normal_prior(p, "estimand.log_hr_prior")
}

LOG_HR_LABEL <- "marginal log hazard ratio (treatment vs control, no covariates) of a proportional-hazards piecewise-exponential working model: treatment hazard = control hazard x exp(log_hr) in every interval, with the method's control prior on the control hazards"

# Proportional-hazards working model with Gamma(shape_k, rate_k) control priors (independent across intervals): given
# beta = log HR the control hazards are conjugate, lambda_k | beta ~ Gamma(shape_k + r_ck + r_tk, rate_k + E_ck + e^beta E_tk),
# so p(beta | data) is known up to a constant in one dimension:
#   log p(beta | D) = log N(beta; m, s^2) + beta sum_k r_tk - sum_k (shape_k + r_ck + r_tk) log(rate_k + E_ck + e^beta E_tk).
# The log term is evaluated as a log-sum-exp (no overflow for wide priors; an interval without treatment exposure drops out).
# The density is log-concave: its score -(beta - m)/s^2 + sum_k r_tk - sum_k c_k plogis(beta + log E_tk - log(rate_k + E_ck))
# decreases strictly, so the mode is the root of the score, bracketed by expanding an interval until the signs differ. The
# curvature at the mode gives a scale sd0; the range mode +- 15 sd0 is widened until both ends are 40 log units below the
# mode, and the trapezoid grid has at least 100 points per sd0 (4001 to 200001 points); draws by inverse CDF.
# prior: N(mean, sd^2) on beta, or list(dist = "gamma_hr", shape, rate), a Gamma prior on the hazard ratio exp(beta) (the
# elastic prior's, 42_engine_elastic_survival.R), whose log density on the beta scale is shape beta - rate exp(beta) and keeps
# the posterior log-concave.
# The working model's log posterior density of beta (up to a constant) with its score and information, for the Gamma
# control prior (shape_k, rate_k); lp is vectorised over beta. Shared by log_hr_gamma_quadrature and, for NPP's mixture
# over a0, log_hr_gamma_mixture.
log_hr_working_model <- function(shape, rate, cc, tt, prior) {
  c_k <- shape + cc$r + tt$r; la <- log(rate + cc$E)
  lb <- ifelse(tt$E > 0, log(pmax(tt$E, .Machine$double.xmin)), -Inf)
  if (identical(prior$dist, "gamma_hr")) {
    centre <- 0
    lpr <- function(b) prior$shape * b - prior$rate * exp(b); spr <- function(b) prior$shape - prior$rate * exp(b); ipr <- function(b) prior$rate * exp(b)
  } else {
    centre <- prior$mean
    lpr <- function(b) dnorm(b, prior$mean, prior$sd, log = TRUE); spr <- function(b) -(b - prior$mean) / prior$sd^2; ipr <- function(b) 1 / prior$sd^2
  }
  lp <- function(beta) {
    out <- lpr(beta) + beta * sum(tt$r)
    for (k in seq_along(c_k)) if (is.finite(lb[k])) {
      x <- beta + lb[k]; m <- pmax(la[k], x); out <- out - c_k[k] * (m + log1p(exp(-abs(la[k] - x))))
    } else out <- out - c_k[k] * la[k]
    out
  }
  score <- function(b) spr(b) + sum(tt$r) - sum(c_k * stats::plogis(b + lb - la))
  info <- function(b) { p <- stats::plogis(b + lb - la); ipr(b) + sum(c_k * p * (1 - p)) }
  list(lp = lp, score = score, info = info, centre = centre)
}

# Mean, sd, quantile function and inverse-CDF draws of a density given on a grid (trapezoid rule, uneven steps allowed).
log_hr_grid_summary <- function(g, dens, nd) {
  n_grid <- length(g)
  w <- diff(g); cdf <- c(0, cumsum(w * (dens[-1] + dens[-n_grid]) / 2)); Z <- tail(cdf, 1)
  dens <- dens / Z; cdf <- cdf / Z
  q <- function(p) stats::approx(cdf, g, xout = p, ties = "ordered")$y
  m <- sum(w * (g[-1] * dens[-1] + g[-n_grid] * dens[-n_grid]) / 2)
  v <- sum(w * ((g[-1] - m)^2 * dens[-1] + (g[-n_grid] - m)^2 * dens[-n_grid]) / 2)
  list(draws = q(stats::runif(nd)), mean = m, sd = sqrt(v), quantile = q, grid = range(g), n_grid = n_grid)
}

log_hr_gamma_quadrature <- function(shape, rate, cc, tt, prior, nd, n_grid = 4001) {
  wm <- log_hr_working_model(shape, rate, cc, tt, prior)
  lp <- wm$lp; score <- wm$score; info <- wm$info; centre <- wm$centre
  lo <- centre - 1; hi <- centre + 1; width <- 1
  for (it in 1:200) { if (score(lo) > 0) break; width <- 2 * width; lo <- centre - width }
  width <- 1
  for (it in 1:200) { if (score(hi) < 0) break; width <- 2 * width; hi <- centre + width }
  if (!(score(lo) > 0 && score(hi) < 0)) stop("log HR quadrature: could not bracket the posterior mode")
  mode <- stats::uniroot(score, c(lo, hi), tol = 1e-12)$root
  sd0 <- 1 / sqrt(info(mode))
  lmax <- lp(mode); lo <- mode - 15 * sd0; hi <- mode + 15 * sd0
  for (it in 1:60) { if (lp(lo) < lmax - 40) break; lo <- mode - (mode - lo) * 2 }
  for (it in 1:60) { if (lp(hi) < lmax - 40) break; hi <- mode + (hi - mode) * 2 }
  n_grid <- as.integer(min(200001, max(n_grid, ceiling(100 * (hi - lo) / sd0) + 1)))
  g <- seq(lo, hi, length.out = n_grid)
  lg <- lp(g)
  # A Gamma prior on the hazard ratio with a small shape and no treatment events leaves a tail thousands of log units long
  # on one side and a steep edge on the other, which the capped uniform grid cannot resolve: halve every grid step across
  # which the log density, where it matters (within 30 log units of its top), changes by more than 0.1, until none does;
  # refuse if that needs more than a million points. The trapezoid sums below take uneven steps.
  if (identical(prior$dist, "gamma_hr")) {
    for (it in 1:60) {
      top <- max(lg); near <- lg > top - 30
      bad <- which(abs(diff(lg)) > 0.1 & (near[-1] | near[-length(g)]))
      if (!length(bad)) break
      mid <- (g[bad] + g[bad + 1]) / 2
      o <- order(c(g, mid)); g <- c(g, mid)[o]; lg <- c(lg, lp(mid))[o]
      if (length(g) > 1e6) break
    }
    if (length(bad))
      stop(sprintf("the hazard ratio's posterior is too wide to integrate accurately with hr_prior Gamma(%g, %g) (%d treatment events); use a larger shape, such as the default 0.01", prior$shape, prior$rate, as.integer(sum(tt$r))), call. = FALSE)
    n_grid <- length(g)
  }
  out <- log_hr_grid_summary(g, exp(lg - max(lg)), nd)
  out$grid <- c(lo, hi)
  out
}

# The same working model when the control prior is a mixture over a0 (NPP: Gamma(shape(a0), rate(a0)) at the a0 nodes
# with posterior weights w): the log HR posterior is the mixture sum_j w_j p(beta | data, a0_j). The weights are a0's
# posterior under the method's own model (NPP: from the current controls; the treatment arm, with its own hazards there,
# carries no information on a0), the same a0 as for RMST and survival: a cut, not the joint posterior of (a0, beta) under
# the working model, which would also let the treatment arm move a0 where proportional hazards fail. Each node's density is
# evaluated on one common grid and normalised there, then mixed; mean, sd, interval and draws come from the mixture.
# The grid spans the per-node ranges of log_hr_gamma_quadrature at the smallest, the weighted mean and the largest a0
# that carry weight, widened until every node's log density is 40 units below its top at both ends, with at least 100
# points per posterior sd of the narrowest node. Normal prior on beta only (the estimand's log_hr_prior).
log_hr_gamma_mixture <- function(shapes, rates, w, cc, tt, prior, nd, n_grid = 4001) {
  keep <- which(w > max(w) * 1e-14)
  shapes <- shapes[keep]; rates <- rates[keep]; w <- w[keep] / sum(w[keep])
  am <- sum(w * seq_along(w))
  probe <- unique(c(1L, as.integer(round(am)), length(w)))
  fits <- lapply(probe, function(j) log_hr_gamma_quadrature(shapes[[j]], rates[[j]], cc, tt, prior, 1L, n_grid))
  lo <- min(vapply(fits, function(f) f$grid[1], 0)); hi <- max(vapply(fits, function(f) f$grid[2], 0))
  sd0 <- min(vapply(fits, `[[`, 0, "sd"))
  wms <- lapply(seq_along(w), function(j) log_hr_working_model(shapes[[j]], rates[[j]], cc, tt, prior))
  for (it in 1:20) {
    G <- as.integer(min(200001, max(n_grid, ceiling(100 * (hi - lo) / sd0) + 1)))
    g <- seq(lo, hi, length.out = G)
    dens <- numeric(G); wide <- FALSE
    for (j in seq_along(w)) {
      lg <- wms[[j]]$lp(g); top <- max(lg)
      if (lg[1] > top - 40 || lg[G] > top - 40) { wide <- TRUE; break }
      d <- exp(lg - top); step <- diff(g)
      dens <- dens + w[j] * d / sum(step * (d[-1] + d[-G]) / 2)
    }
    if (!wide) break
    half <- (hi - lo); lo <- lo - half / 2; hi <- hi + half / 2
  }
  if (wide) stop("log HR mixture over a0: could not bound the range of the posterior", call. = FALSE)
  if ((hi - lo) / (G - 1) > sd0 / 20)
    stop("log HR mixture over a0: the posterior is too wide at small a0 and too narrow at large a0 for one grid; request survival and RMST quantities only, or a narrower log_hr_prior", call. = FALSE)
  log_hr_grid_summary(g, dens, nd)
}

SURVIVAL_QUANTITY_NOTE <- c(rmst_control = "RMST of the control arm up to t*", rmst_treatment = "RMST of the treatment arm up to t*",
                            rmst_difference = "RMST difference at t*, treatment minus control", survival_control = "control survival at t*",
                            survival_treatment = "treatment survival at t*", log_hr = "marginal log hazard ratio, treatment vs control")

# Common output block from draws of the control hazards (draws x K): the treatment hazards are drawn from their conjugate
# posterior (as many draws, after the control draws, under the plan's seed), then RMST and survival at t* per draw, the
# decision probabilities and posterior curves of S(t) on a grid. `log_hr` is NULL, a list(draws, mean, sd, quantile, basis)
# or a function returning one, called after the treatment draws so that asking for log_hr leaves the RMST draws unchanged.
# `chains` (MCMC control draws stacked chain by chain) makes the Monte Carlo SE use the effective sample size.
# `population` (draws x N hazard multipliers of a covariate model, see surv_at) averages every survival and RMST over
# those N participants (Lc and treatment_hazards are then the hazards at covariates 0).
# rmst: optional list(control =, treatment =) of RMST-at-t* draws (one per row of Lc) computed by the engine from its own
# model (PS commensurate Weibull, closed form); when given, they replace the piecewise-constant integral of Lc / Lt.
assemble_survival <- function(Lc, dataset, estimand, execution, rules, log_hr = NULL, basis = "monte_carlo", chains = NULL, treatment_hazards = NULL,
                              population = NULL, rmst = NULL) {
  level <- execution$credible_level %||% 0.95
  b <- surv_breaks(dataset)
  ts <- survival_t_star(dataset, estimand)
  nd <- nrow(Lc)
  if (nd < 1000) stop(sprintf("%d posterior draws; the survival summaries need at least 1000 (n_draws, or mcmc chains x iter / thin)", nd), call. = FALSE)
  if (is.null(treatment_hazards)) {
    tp <- need_gamma_prior(estimand$treatment_prior, "estimand.treatment_prior")
    tt <- arm_surv(dataset$current$treatment)
    Lt <- rgamma_matrix(nd, tp$shape + tt$r, tp$rate + tt$E)
  } else {
    Lt <- treatment_hazards
    if (!is.matrix(Lt) || !identical(dim(Lt), dim(Lc)) || any(!is.finite(Lt)) || any(Lt < 0))
      stop("treatment hazards must be a finite nonnegative matrix matching control draws", call. = FALSE)
  }
  if (is.function(log_hr)) log_hr <- log_hr()
  M <- population
  if (!is.null(M) && (!is.matrix(M) || nrow(M) != nd || !ncol(M) || any(!is.finite(M)) || any(M <= 0)))
    stop("population must be a finite positive matrix with one row per draw", call. = FALSE)
  if (!is.null(rmst) && (length(rmst$control) != nd || length(rmst$treatment) != nd || any(!is.finite(c(rmst$control, rmst$treatment)))))
    stop("rmst draws must be finite, one per control-hazard draw", call. = FALSE)
  draws <- list(rmst_control = rmst$control %||% rmst_at(Lc, ts$value, b, M), rmst_treatment = rmst$treatment %||% rmst_at(Lt, ts$value, b, M),
                survival_control = surv_at(Lc, ts$value, b, M), survival_treatment = surv_at(Lt, ts$value, b, M))
  draws$rmst_difference <- draws$rmst_treatment - draws$rmst_control
  est <- lapply(draws[c("rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment")],
                draw_summary, level = level, basis = basis)
  if (!is.null(log_hr)) {
    draws$log_hr <- log_hr$draws
    est$log_hr <- if (!is.null(log_hr$quantile))
      list(mean = log_hr$mean, median = log_hr$quantile(0.5), sd = log_hr$sd,
           interval = list(type = "equal_tailed_credible", level = level, lower = log_hr$quantile((1 - level) / 2), upper = log_hr$quantile(1 - (1 - level) / 2)),
           basis = log_hr$basis %||% "quadrature")
      else draw_summary(log_hr$draws, level, basis = log_hr$basis %||% "mcmc")
  }
  missing <- setdiff(vapply(rules, function(r) as.character(r$quantity), character(1)), names(draws))
  if (length(missing)) stop(sprintf("decision rule quantity not available: %s", paste(missing, collapse = ", ")), call. = FALSE)
  grid <- sort(unique(c(seq(0, tail(b, 1), length.out = 41), b, ts$value)))
  band <- function(L) {
    S <- vapply(grid, function(t) surv_at(L, t, b, M), numeric(nd))
    list(median = unname(apply(S, 2, stats::median)), lower = unname(apply(S, 2, stats::quantile, (1 - level) / 2)),
         upper = unname(apply(S, 2, stats::quantile, 1 - (1 - level) / 2)))
  }
  list(estimates = est,
       # from the draws (basis monte_carlo or mcmc, with the Monte Carlo SE). Treatment hazards drawn here (when no
       # treatment_hazards are passed) are independent draws even when the control's are MCMC; log_hr draws from its quadrature are independent (inverse
       # CDF), MCMC draws of it are labelled as its estimate is
       decision_probabilities = decision_probs(rules, draws, chains = chains,
                                               basis = c(list(default = basis, log_hr = if (is.null(log_hr$quantile)) log_hr$basis %||% "mcmc" else "monte_carlo"),
                                                         if (is.null(treatment_hazards)) list(rmst_treatment = "monte_carlo", survival_treatment = "monte_carlo"))),
       mc_se_mean_rd = (function(e) if (is.finite(e)) stats::sd(draws$rmst_difference) / sqrt(e))(survival_ess(draws$rmst_difference, chains)),
       survival = list(t_star = ts$value, t_star_source = ts$source, time_unit = dataset$endpoint$time_unit %||% "unspecified",
                       time_breaks = b, n_draws = nd,
                       log_hr = list(computed = !is.null(log_hr), label = "marginal", definition = LOG_HR_LABEL,
                                     prior = if (!is.null(log_hr)) log_hr_prior(estimand)),
                       curves = list(time = grid, level = level, control = band(Lc), treatment = band(Lt))))
}

# ---- power prior with fixed a0 (NO_BORROW: a0 = 0, FULL_POOL: a0 = 1) ------------------------------------------------
# Poisson likelihood of each interval's events given exposure: L_h(lambda_k) proportional to lambda_k^r_hk exp(-lambda_k E_hk),
# so the control prior of lambda_k is Gamma(a + sum_h a0_h r_hk, b + sum_h a0_h E_hk) with Gamma(a, b) = control_vague_prior,
# and the current control data add (r_ck, E_ck).
pp_fixed_gamma_prior <- function(hs, a0, vague) {
  zero <- rep(0, hs$K)   # one value per interval, also without historical studies
  list(shape = vague$shape + if (hs$H) colSums(a0 * hs$r) else zero, rate = vague$rate + if (hs$H) colSums(a0 * hs$E) else zero)
}

engine_pp_fixed_survival <- function(dataset, params, estimand, execution, rules = list()) {
  hs <- hist_surv(dataset)
  a0 <- params$a0
  if (is.null(a0)) stop("PP_FIXED requires params$a0")
  if (!identical(params$engine %||% "analytic", "analytic")) stop("survival PP_FIXED has only the analytic engine")
  a0 <- as.numeric(unlist(a0))
  if (any(a0 < 0 | a0 > 1)) stop("a0 must lie in [0, 1]")
  if (hs$H == 0) a0 <- numeric(0) else if (length(a0) == 1) a0 <- rep(a0, hs$H) else if (length(a0) != hs$H) stop("a0 must be a scalar or have one value per historical study")
  vague <- need_gamma_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  pr <- pp_fixed_gamma_prior(hs, a0, vague)
  cc <- arm_surv(dataset$current$control); tt <- arm_surv(dataset$current$treatment)
  nd <- execution$n_draws
  set.seed(execution$seed)
  Lc <- rgamma_matrix(nd, pr$shape + cc$r, pr$rate + cc$E)
  lhr <- if (wants_log_hr(estimand, rules)) function() c(log_hr_gamma_quadrature(pr$shape, pr$rate, cc, tt, log_hr_prior(estimand), nd), list(basis = "quadrature")) else NULL
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = lhr)
  K <- hs$K
  out$borrowing <- list(
    prior_ess = list(list(value = sum(pr$shape), definition = "gamma_shape_events",
                          note = "effective number of events of the control prior: the sum over intervals of the Gamma shapes (= the ELIR ENE of a Gamma prior on the hazard, one event = unit information on the log hazard)")),
    weight = list(value = if (hs$H) mean(a0) else 0, definition = "a0_fixed",
                  note = if (hs$H && length(unique(a0)) > 1) paste0("per-study a0: ", paste(sprintf("%s=%g", hs$id, a0), collapse = ", ")) else "common a0 for all historical studies"),
    prior_description = sprintf("control hazard of each of %d intervals ~ Gamma(%g + sum_h a0 r_hk, %g + sum_h a0 E_hk) (Poisson likelihood of each historical interval raised to a0), a0 = %s",
                                K, vague$shape, vague$rate, if (hs$H) paste(signif(a0, 4), collapse = ",") else "n/a"),
    control_prior_mixture = lapply(seq_len(K), function(k) list(weight = 1, shape = pr$shape[k], rate = pr$rate[k], interval = k, component = "power_prior")),
    survival_ene = list(posterior = pr$shape + cc$r, reference = vague$shape + cc$r,
                        reference_label = "no borrowing: the control vague prior and the current control data (closed form)"))
  out$engine <- engine_meta("analytic", "borrowengines", "engine_pp_fixed_survival")
  out
}

# ---- comparison block (common currency, 21_comparison_metrics.R) ------------------------------------------------------
# Effective number of events (ENE, RN2020 Sec. 2.3): per interval the ELIR ESS of the effective control prior of the log
# hazard with one event as the unit of information (RBesT::ess(sigma = 1)); a Gamma(shape, rate) prior on the hazard has
# ELIR exactly shape. Summed over intervals (ignores correlation between intervals, as RN2020 do). The ends of the
# borrowed-fraction scale: the vague prior (sum of its shapes) and full pooling (vague shape + every historical event).
# Borrowed events: the method's posterior ENE minus the posterior ENE of its no-borrowing reference (engine-supplied in
# borrowing$survival_ene; NO_BORROW's closed form for the conjugate methods, the stratified current-only fit for SURV_EXNEX).
# Prior-predictive check: the current control's total events X under the effective prior, X | lambda ~ Poisson(sum_k
# lambda_k E_ck), by Monte Carlo (engine-supplied for SURV_EXNEX, whose intervals are correlated through the MAP prior).

ENE_DEFINITION <- "effective number of events (ENE, Roychoudhury & Neuenschwander 2020 Sec. 2.3) of the effective control prior: per interval the ELIR ESS of the log hazard with one event as the unit of information (RBesT::ess(method = 'elir', sigma = 1); a Gamma(shape, rate) hazard prior has ELIR = shape), summed over intervals"
PRIOR_PREDICTIVE_DEFINITION_SURVIVAL <- "Box (1980) prior-predictive tail probabilities of the current control's total events X under the effective control prior, X | hazards ~ Poisson(sum_k lambda_k E_ck), by Monte Carlo; two-sided = min(1, 2 * min(lower, upper))"
EFFECTIVE_PRIOR_DEFINITION_SURVIVAL <- "per interval, the prior the method applies to the current control hazard (Gamma components on the hazard, or normal components on the log hazard) after any data-dependent weight is set (see control_prior_mixture)"

interval_ene <- function(comps) {
  if (all(vapply(comps, function(k) !is.null(k$shape), logical(1)))) {
    if (length(comps) > 1) stop("ENE of a Gamma mixture is not implemented")
    return(as.numeric(comps[[1]]$shape))
  }
  if (!requireNamespace("RBesT", quietly = TRUE)) stop("RBesT is needed for the ENE of a normal-mixture prior")
  mix <- do.call(RBesT::mixnorm, c(lapply(comps, function(k) c(as.numeric(k$weight), as.numeric(k$mean), as.numeric(k$sd))), list(sigma = 1)))
  unname(suppressMessages(RBesT::ess(mix, method = "elir", sigma = 1)))
}

survival_prior_predictive <- function(x, mu) {
  # x = observed total events, mu = prior-predictive Poisson means (one per prior draw)
  lower <- mean(stats::ppois(x, mu)); upper <- mean(stats::ppois(x - 1, mu, lower.tail = FALSE))
  list(p_lower = lower, p_upper = upper, p_two_sided = min(1, 2 * min(lower, upper)))
}

comparison_block_survival <- function(borrowing, dataset, estimand, execution = list(seed = 1, n_draws = 20000)) {
  cpm <- borrowing$control_prior_mixture
  if (is.null(cpm) || !length(cpm)) return(NULL)
  hs <- hist_surv(dataset); K <- hs$K
  # the no-borrowing end of the scale: the engine's own vague hazard prior where it has one (borrowing$vague_prior), else the plan's
  vague <- need_gamma_prior(borrowing$vague_prior %||% estimand$control_vague_prior, "estimand.control_vague_prior")
  cc <- arm_surv(dataset$current$control)
  by_k <- split(cpm, vapply(cpm, function(k) as.integer(k$interval), integer(1)))
  if (!identical(sort(as.integer(names(by_k))), seq_len(K))) stop("control_prior_mixture needs components for every interval")
  ene_k <- vapply(seq_len(K), function(k) interval_ene(by_k[[as.character(k)]]), numeric(1))
  ene0 <- K * vague$shape
  ene1 <- K * vague$shape + if (hs$H) sum(hs$r) else 0
  pp <- borrowing$survival_prior_predictive
  if (is.null(pp)) {
    if (!all(vapply(cpm, function(k) !is.null(k$shape), logical(1))))
      stop("prior predictive of a normal-mixture survival prior must be supplied by the engine")
    set.seed(execution$seed %||% 1)
    nd <- execution$n_draws %||% 20000
    L <- rgamma_matrix(nd, vapply(seq_len(K), function(k) by_k[[as.character(k)]][[1]]$shape, 0), vapply(seq_len(K), function(k) by_k[[as.character(k)]][[1]]$rate, 0))
    pp <- list(mu = as.numeric(L %*% cc$E))
  }
  tails <- survival_prior_predictive(sum(cc$r), pp$mu)
  se <- borrowing$survival_ene
  out <- list(
    effective_control_prior_definition = EFFECTIVE_PRIOR_DEFINITION_SURVIVAL,
    historical_events_total = if (hs$H) sum(hs$r) else 0,
    ene_unit = "events",
    prior_ess_elir = sum(ene_k), prior_ene_by_interval = I(ene_k),   # I(): an array also with one interval
    vague_prior_ess_elir = ene0, full_pooling_ess_elir = ene1, borrowed_ess = sum(ene_k) - ene0,
    prior_predictive = c(list(events_control = sum(cc$r), exposure_control = sum(cc$E), expected_events = mean(pp$mu)), tails,
                         list(definition = PRIOR_PREDICTIVE_DEFINITION_SURVIVAL)),
    ess_definition = ENE_DEFINITION)
  if (ene1 - ene0 > 1e-9) out$borrowed_fraction <- (sum(ene_k) - ene0) / (ene1 - ene0)
  if (!is.null(se)) {
    out$posterior_ene <- sum(se$posterior)
    out$reference_posterior_ene <- sum(se$reference)
    out$borrowed_events <- sum(se$posterior) - sum(se$reference)
    out$borrowed_events_reference <- se$reference_label
  }
  out
}
