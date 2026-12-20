# Elastic prior, step version (ELASTIC_PRIOR 1.0): Jiang, Nie & Yuan (2023), Biometrics 79:49-60, equations (1), (5), (6).
# The control prior is the historical posterior "stretched" by g(T) in {0, 1}:
#   binary      theta_c ~ Beta(g (a + x_h), g (b + n_h - x_h)),  T = max(n_c, n_h)^(-1/4) x Pearson chi-square of the 2 x 2 table
#   continuous  theta_c ~ N(ybar_h, sigma_h^2 / (n_h g)),         T = max(n_c, n_h)^(-1/4) x |ybar_c - ybar_h| / (s_p sqrt(1/n_h + 1/n_c))
#               (s_p the pooled sd, as in the paper)
# g = 1 when T <= t_q0 and 0 otherwise; g = 0 means the vague prior alone (the paper's "no borrowing"). t_q0 is the q0
# quantile of T when the current control comes from the historical estimate and the historical data are held fixed (the
# congruent case, as in the paper's calibration and Zhenyu's T_distr), computed exactly: binary by enumerating
# x_c ~ Binomial(n_c, x_h / n_h) (the smallest t with P(T <= t) >= q0, statistics compared exactly); continuous with ybar_c ~ N(ybar_h, s_h^2 / n_c) and (n_c - 1) s_c^2 / s_h^2 ~ chi-square(n_c - 1),
# whose T distribution depends on n_h and n_c only (s_h cancels): P(T <= t) is one integral over the chi-square. The paper picks
# q0 by a utility search at the design stage and the authors' examples hard-code it (0.91 binary, 0.987 continuous in the
# replication scripts), so q0 is required here. With g in {0, 1} the prior is the fixed power prior with a0 = g on the
# plan's control vague prior, so the posterior is that of PP_FIXED's analytic engine.
# Not here: the logistic g (equation 2) and its calibration, several historical studies (the paper's elastic MAP),
# covariates in T (Appendix H), survival.

# The 2 x 2 Pearson chi-square in its count form N (ad - bc)^2 / (row1 row2 col1 col2). For one historical study and n_c
# fixed only the ratio (ad - bc)^2 / (col1 col2) changes with x_c, and both parts are exact integers, so statistics are
# ranked and tied exactly (products compared error-free), not through rounded floating-point values.
elastic_T_binary <- function(xh, nh, xc, nc) {
  c1 <- xh + xc; c2 <- nh + nc - c1
  if (c1 <= 0 || c2 <= 0) return(0)   # all responders or none in both groups: no difference
  D <- xh * (nc - xc) - (nh - xh) * xc
  max(nh, nc)^(-1 / 4) * (nh + nc) * D^2 / ((nh * nc) * (c1 * c2))
}

# Exact comparison of integer products D_a^2 q_b and D_b^2 q_a (up to about 2^159) with base-2^24 limbs; every factor is
# an integer below 2^53, so each limb product is exact in a double.
elastic_limbs <- function(x) { out <- numeric(0); while (x > 0) { r <- x %% 16777216; out <- c(out, r); x <- (x - r) / 16777216 }; out }
elastic_bigmul <- function(a, b) {
  if (!length(a) || !length(b)) return(numeric(0))
  res <- numeric(length(a) + length(b))
  for (i in seq_along(a)) for (j in seq_along(b)) res[i + j - 1] <- res[i + j - 1] + a[i] * b[j]
  for (k in seq_len(length(res) - 1)) { carry <- floor(res[k] / 16777216); res[k] <- res[k] - carry * 16777216; res[k + 1] <- res[k + 1] + carry }
  while (length(res) && res[length(res)] == 0) res <- res[-length(res)]
  res
}
elastic_bigcmp <- function(a, b) {
  if (length(a) != length(b)) return(sign(length(a) - length(b)))
  for (k in rev(seq_along(a))) if (a[k] != b[k]) return(sign(a[k] - b[k]))
  0
}

# T for every x_c = 0..n_c and an exact tie-group rank (1 = smallest): within a run of nearly equal values the order and
# ties come from comparing D_a^2 q_b with D_b^2 q_a exactly (q = col1 col2); every member of a tie group gets the group's T.
elastic_binary_table <- function(xh, nh, nc) {
  k <- 0:nc
  c1 <- xh + k; c2 <- nh + nc - c1
  ok <- c1 > 0 & c2 > 0
  D <- ifelse(ok, abs(xh * (nc - k) - (nh - xh) * k), 0); q <- ifelse(ok, c1 * c2, 1)
  if (any(D >= 2^53 | q >= 2^53)) stop("ELASTIC_PRIOR: sample sizes too large for the exact comparison of the statistics", call. = FALSE)
  Tf <- vapply(k, function(x) elastic_T_binary(xh, nh, x, nc), numeric(1))
  Dl <- lapply(D, elastic_limbs); ql <- lapply(q, elastic_limbs)
  cmp <- function(a, b) elastic_bigcmp(elastic_bigmul(elastic_bigmul(Dl[[a]], Dl[[a]]), ql[[b]]),
                                       elastic_bigmul(elastic_bigmul(Dl[[b]], Dl[[b]]), ql[[a]]))
  o <- order(Tf)
  grp <- integer(length(k)); g <- 0L; i <- 1L
  while (i <= length(o)) {   # a run of values within 1e-12 of each other (relative), ordered and tied exactly
    j <- i
    while (j < length(o) && Tf[o[j + 1]] - Tf[o[i]] <= 1e-12 * max(Tf[o[j + 1]], 1e-300)) j <- j + 1L
    run <- o[i:j]
    if (length(run) > 1) for (a in 2:length(run)) { b <- a; while (b > 1 && cmp(run[b], run[b - 1]) < 0) { run[c(b - 1, b)] <- run[c(b, b - 1)]; b <- b - 1 } }
    for (a in seq_along(run)) {
      if (a == 1 || cmp(run[a], run[a - 1]) != 0) g <- g + 1L
      grp[run[a]] <- g
    }
    i <- j + 1L
  }
  Tf <- Tf[match(seq_len(g), grp)][grp]   # one T per tie group
  # the smaller of the two rates, so rounding xh / nh near 1 is not amplified by the powers in dbinom
  prob <- if (2 * xh > nh) stats::dbinom(nc - k, nc, (nh - xh) / nh) else stats::dbinom(k, nc, xh / nh)
  list(T = Tf, group = grp, prob = prob)
}

# the smallest tie group whose cumulative probability under agreement reaches q0; returns its T and its group rank
elastic_threshold_binary <- function(xh, nh, nc, q0, tab = elastic_binary_table(xh, nh, nc)) {
  pg <- rowsum(tab$prob, tab$group, reorder = TRUE)[, 1]
  # q0 itself is the target; the slack only absorbs the rounding of the probabilities summed so far (a few ulps per
  # term added), so a group just below q0 (e.g. 0.9099999999992 for q0 = 0.91) is not taken for one that reaches it
  slack <- 1e-15 + 4 * .Machine$double.eps * seq_along(pg)
  gq <- unname(which(cumsum(pg) >= q0 - slack)[1])
  structure(tab$T[match(gq, tab$group)], group = gq)
}

elastic_T_normal <- function(h, cc) {
  sp <- sqrt(((h$n - 1) * h$sd^2 + (cc$n - 1) * cc$sd^2) / (h$n + cc$n - 2))
  max(h$n, cc$n)^(-1 / 4) * abs(cc$mean - h$mean) / (sp * sqrt(1 / h$n + 1 / cc$n))
}

# T = m |Z| / sqrt(n_c) / sqrt((n_h - 1 + W) / (n_h + n_c - 2) x (1 / n_h + 1 / n_c)), Z ~ N(0, 1), W ~ chi-square(n_c - 1)
# integrated over the chi-square's probability scale, u = pchisq(w), so the quadrature sees all of its mass for any n_c
elastic_cdf_normal <- function(t, nh, nc) {
  m <- max(nh, nc)^(-1 / 4)
  k <- function(w) sqrt(nc * (nh - 1 + w) / (nh + nc - 2) * (1 / nh + 1 / nc)) / m
  stats::integrate(function(u) 2 * stats::pnorm(t * k(stats::qchisq(u, nc - 1))) - 1, 0, 1, rel.tol = 1e-10, subdivisions = 1000L)$value
}
elastic_threshold_normal <- function(nh, nc, q0) {
  if (nc < 2) stop("ELASTIC_PRIOR needs at least two current control patients on a continuous endpoint (T uses their sd)", call. = FALSE)
  hi <- 1
  while (elastic_cdf_normal(hi, nh, nc) < q0) {
    hi <- 2 * hi
    if (hi > 1e6) stop("could not bracket the elastic threshold (q0 too close to 1)", call. = FALSE)
  }
  stats::uniroot(function(t) elastic_cdf_normal(t, nh, nc) - q0, c(0, hi), tol = 1e-12)$root
}

engine_elastic_prior <- function(dataset, params, estimand, execution, rules = list()) {
  q0 <- params$q0
  if (is.null(q0)) stop("ELASTIC_PRIOR requires q0 (the quantile of T under agreement that sets the borrowing threshold); it has no default", call. = FALSE)
  q0 <- as.numeric(q0)
  if (length(q0) != 1 || !is.finite(q0) || q0 <= 0 || q0 >= 1) stop("q0 must be a number strictly between 0 and 1", call. = FALSE)
  if (!identical(params$engine %||% "analytic", "analytic")) stop("ELASTIC_PRIOR has only the analytic engine", call. = FALSE)
  if (is_survival(dataset)) stop("ELASTIC_PRIOR runs on binary and continuous endpoints only", call. = FALSE)
  H <- length(dataset$historical %||% list())
  if (H != 1) stop(sprintf("ELASTIC_PRIOR uses exactly one historical study (the step version of the paper's single-study prior); this dataset has %d", H), call. = FALSE)
  if (is_continuous(dataset)) {
    hn <- hist_normal(dataset); h <- list(n = hn$n, mean = hn$mean, sd = hn$sd)
    cc <- arm_normal(dataset$current$control)
    if (h$n + cc$n <= 2) stop("ELASTIC_PRIOR needs more than two patients in the historical and current control groups together", call. = FALSE)
    stat <- elastic_T_normal(h, cc); thr <- elastic_threshold_normal(h$n, cc$n, q0)
    nh <- h$n; diff_note <- sprintf("historical mean %.4g vs current control mean %.4g", h$mean, cc$mean)
    t_label <- "max(n_c, n_h)^(-1/4) x |two-sample t statistic| (pooled sd)"
    thr_label <- "t_q0 = the q0 quantile of T with the historical mean and sd fixed and the current control drawn from them (exact; depends on n_h and n_c only)"
  } else {
    hc <- hist_counts(dataset)
    xc <- dataset$current$control$x; nc <- dataset$current$control$n
    tab <- elastic_binary_table(hc$x, hc$n, nc)
    thr <- elastic_threshold_binary(hc$x, hc$n, nc, q0, tab)
    stat <- tab$T[xc + 1]; g_bin <- as.numeric(tab$group[xc + 1] <= attr(thr, "group")); thr <- as.numeric(thr)
    nh <- hc$n; diff_note <- sprintf("historical rate %.4g vs current control rate %.4g", hc$x / hc$n, xc / nc)
    t_label <- "max(n_c, n_h)^(-1/4) x Pearson chi-square of the 2 x 2 table (no continuity correction)"
    thr_label <- sprintf("t_q0 = the q0 quantile of T over x_c ~ Binomial(%g, %.4g), enumerated", nc, hc$x / hc$n)
  }
  g <- if (is_continuous(dataset)) as.numeric(stat <= thr) else g_bin
  out <- engine_pp_fixed_analytic(dataset, list(a0 = g), estimand, execution, rules)
  out$borrowing$weight <- list(value = g, definition = "elastic_g",
                               note = sprintf("step elastic function: T = %.4g %s t_q0 = %.4g (q0 = %g) -> g = %d (%s)",
                                              stat, if (g == 1) "<=" else ">", thr, q0, g, if (g == 1) "the whole historical posterior" else "the vague prior alone"))
  out$borrowing$conflict_diagnostics <- list(statistic = stat, statistic_definition = t_label, threshold = thr, threshold_definition = thr_label,
                                             q0 = q0, g = g, historical_sample_size = nh, prior_ess_paper = g * nh, difference = diff_note)
  out$borrowing$prior_description <- sprintf("elastic prior (step): %s; control prior = %s", out$borrowing$weight$note, out$borrowing$prior_description)
  out$engine <- engine_meta("analytic", "borrowengines", "engine_elastic_prior (step elastic function, Jiang, Nie & Yuan 2023 eq. 5)")
  out
}
