# Test-then-pool (frequentist dynamic pooling; Viele et al. 2014, Pharm Stat 13:41-54, Sections 2.1 and 2.3).
# Step 1: two-sided Fisher exact test of H0: historical control rate = current control rate (the test that reproduces
# the paper's pooling range, 109-149 responders at alpha 0.10; the Pearson chi-square stays as test = chisq only to
# reproduce earlier results). Not rejected at alpha_test -> the historical controls (several studies added up) join the
# current control arm; rejected -> current controls only. Step 2 (TEST_THEN_POOL 2.0): the paper's comparison only,
# a one-sided Fisher exact test of treatment against the (possibly pooled) control, difference 0; a decision rule on
# another quantity or another threshold gets no decision (Li, Liu & Snavely 2020's score test could do it; not done).
# Estimates are maximum-likelihood proportions with Wilson score intervals (single rates) and the Newcombe hybrid-score
# interval (risk difference).

wilson_interval <- function(x, n, level = 0.95) {
  z <- stats::qnorm(1 - (1 - level) / 2); p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lower = max(0, centre - half), upper = min(1, centre + half))
}

# Newcombe (1998) method 10: hybrid score interval for p1 - p2 from the two Wilson intervals.
newcombe_interval <- function(x1, n1, x2, n2, level = 0.95) {
  p1 <- x1 / n1; p2 <- x2 / n2
  w1 <- wilson_interval(x1, n1, level); w2 <- wilson_interval(x2, n2, level)
  d <- p1 - p2
  c(lower = d - sqrt((p1 - w1[["lower"]])^2 + (w2[["upper"]] - p2)^2),
    upper = d + sqrt((w1[["upper"]] - p1)^2 + (p2 - w2[["lower"]])^2))
}

engine_test_then_pool <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_test_then_pool_normal(dataset, params, estimand, execution, rules))  # 23_engines_continuous_stage3.R
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("TEST_THEN_POOL requires at least one historical study")
  alpha <- params$alpha_test %||% 0.05
  test <- params$test %||% "fisher"
  if (alpha < 0 || alpha > 1) stop("alpha_test must lie in [0, 1]")
  level <- execution$credible_level %||% 0.95
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  xt <- dataset$current$treatment$x; nt <- dataset$current$treatment$n
  Xh <- sum(hc$x); Nh <- sum(hc$n)
  if (identical(test, "chisq")) {
    tt <- suppressWarnings(stats::prop.test(c(Xh, xc), c(Nh, nc), correct = FALSE))
    stat <- unname(tt$statistic); pval <- unname(tt$p.value); test_label <- "Pearson chi-square, two-sided, no continuity correction"
  } else if (identical(test, "fisher")) {
    tt <- stats::fisher.test(matrix(c(Xh, Nh - Xh, xc, nc - xc), nrow = 2))
    stat <- NA_real_; pval <- unname(tt$p.value); test_label <- "Fisher exact, two-sided"
  } else stop("test must be 'chisq' or 'fisher'")
  if (is.na(pval)) pval <- 1  # both rates 0 or 1: no evidence of a difference
  pooled <- alpha == 0 || pval > alpha   # alpha_test = 0 pools even when the Fisher p-value underflows to 0
  x_use <- if (pooled) xc + Xh else xc
  n_use <- if (pooled) nc + Nh else nc
  p_c <- x_use / n_use; p_t <- xt / nt; rd <- p_t - p_c
  se_c <- sqrt(p_c * (1 - p_c) / n_use); se_t <- sqrt(p_t * (1 - p_t) / nt); se_rd <- sqrt(se_c^2 + se_t^2)
  wc <- wilson_interval(x_use, n_use, level); wt <- wilson_interval(xt, nt, level); nr <- newcombe_interval(xt, nt, x_use, n_use, level)
  fs <- function(est, se, ci, type, note) list(estimate = est, se = se, se_method = "binomial Wald SE (reported; intervals are score-based)",
                                               interval = list(type = type, level = level, lower = unname(ci[["lower"]]), upper = unname(ci[["upper"]])),
                                               basis = "maximum_likelihood", note = note)
  # an arm at 0 or all responders has a zero Wald SE: the SE, z statistic and one-sided p-value of that arm's rate and of
  # the risk difference are then not meaningful (the other arm's rate is unaffected); warned first, not refused
  ctl_edge <- x_use %in% c(0, n_use); trt_edge <- xt %in% c(0, nt)
  edge <- c(if (ctl_edge) sprintf("the %scontrol arm has %d of %d responders", if (pooled) "pooled " else "", x_use, n_use),
            if (trt_edge) sprintf("the treatment arm has %d of %d responders", xt, nt))
  edge_q <- c(if (ctl_edge) "p_control", if (trt_edge) "p_treatment", "risk_difference")
  edge_warning <- if (length(edge)) sprintf("%s: %s Wald SE is 0, so the reported SE of %s is not meaningful (the score intervals and the Fisher exact test are not affected)",
                                            paste(edge, collapse = " and "), if (length(edge) > 1) "their" else "its", paste(edge_q, collapse = ", "))
  pool_note <- if (pooled) sprintf("pooled: %d historical controls added to %d current controls", Nh, nc) else sprintf("not pooled: %d current controls only", nc)
  est <- list(
    p_control = fs(p_c, se_c, wc, "wilson_score_confidence", pool_note),
    p_treatment = fs(p_t, se_t, wt, "wilson_score_confidence", "current treatment arm only"),
    risk_difference = fs(rd, se_rd, nr, "newcombe_hybrid_score_confidence", "treatment minus (possibly pooled) control; Newcombe 1998 method 10"))
  # step 2: the paper's comparison only (treatment vs control, difference 0), one-sided Fisher exact; other rules get none
  paper_rule <- function(r) identical(r$quantity, "risk_difference") && identical(as.numeric(r$threshold %||% 0), 0) &&
    r$direction %in% c("greater", "less")
  fdec <- lapply(Filter(paper_rule, rules), function(r) {
    ft <- stats::fisher.test(matrix(c(xt, x_use, nt - xt, n_use - x_use), nrow = 2), alternative = r$direction)
    list(name = r$name, quantity = r$quantity, direction = r$direction, threshold = r$threshold, p_value = unname(ft$p.value),
         statistic = NULL, test = sprintf("one-sided Fisher exact test, treatment vs %scontrol", if (pooled) "pooled " else ""))
  })
  skipped <- vapply(Filter(Negate(paper_rule), rules), function(r) r$name %||% r$quantity, "")
  skip_warning <- if (length(skipped)) sprintf(
    "test-then-pool tests only the paper's comparison (treatment vs control, risk difference against 0); no decision for %s: other comparisons are not done (Li, Liu & Snavely 2020's score test could do them)",
    paste(skipped, collapse = ", "))
  list(estimates = est,
       decision_probabilities = list(),
       frequentist_decisions = fdec,
       borrowing = list(
         prior_ess = list(list(value = if (pooled) Nh else 0, definition = "historical_n_pooled",
                               note = "number of historical control patients actually pooled (0 or all); not a Beta-prior ESS")),
         weight = list(value = as.numeric(pooled), definition = "pooling_indicator",
                       note = sprintf("%s: p = %.4g vs alpha_test = %g -> %s", test_label, pval, alpha, if (pooled) "pool" else "do not pool")),
         conflict_diagnostics = list(test = test_label, statistic = stat, p_value = pval, alpha_test = alpha, pooled = pooled,
                                     historical_rate = Xh / Nh, current_control_rate = xc / nc, rate_difference = Xh / Nh - xc / nc,
                                     n_historical = Nh, n_current_control = nc),
         prior_description = sprintf("test-then-pool: %s at alpha = %g; %s", test_label, alpha, pool_note),
         # Beta-prior equivalent of the pooling decision (for the cross-method comparison only; the estimator itself is frequentist):
         # pooled = vague prior plus all historical controls, not pooled = vague prior alone.
         control_prior_mixture = local({
           cp <- estimand$control_vague_prior %||% list(a = 1, b = 1)
           list(list(weight = 1, a = cp$a + if (pooled) Xh else 0, b = cp$b + if (pooled) Nh - Xh else 0,
                     component = if (pooled) "pooled_historical_equivalent" else "vague_only"))
         })),
       warnings = c(edge_warning, skip_warning, if (length(fdec)) "the decision rule is reported as a one-sided Fisher exact test (frequentist), not a posterior probability"),
       engine = engine_meta("analytic", "borrowengines", "engine_test_then_pool"))
}
