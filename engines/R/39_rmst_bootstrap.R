# Bootstrap SE of the RMST difference for the two survival engines whose code gives the RMST difference without an SE:
# TAN_TWO_STEP (37_engine_tan.R) and CWPP (38_engine_cwpp.R). Not in either paper (neither has RMST): added for the
# Studio's comparison table, where every method's RMST difference needs an SE.
#
# Current treated patients, current controls and external controls are resampled separately (each group keeps its size)
# and the whole fit is redone, the method's data-dependent weights included. Resample b uses set.seed(seed + b), so the
# draws do not depend on the point fit's random numbers. A resample where the fit fails is counted and left out; the SE
# is the SD of the finite draws.

rmst_boot_draws <- function(d, fit_rmst, B, seed) {
  grp <- ifelse(d$E == 1, 3L, ifelse(d$Z == 1, 1L, 2L))
  idx <- split(seq_len(nrow(d)), grp)                    # treated, current controls, external controls
  draws <- rep(NA_real_, B); errors <- character()
  for (b in seq_len(B)) {
    set.seed(seed + b)
    ii <- unlist(lapply(idx, function(g) g[sample.int(length(g), length(g), replace = TRUE)]), use.names = FALSE)
    v <- tryCatch(suppressWarnings(suppressMessages(fit_rmst(d[ii, , drop = FALSE]))),
                  error = function(e) { errors <<- c(errors, conditionMessage(e)); NA_real_ })
    if (length(v) == 1 && is.finite(v)) draws[b] <- v
  }
  kind <- gsub("[-+]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?", "#", errors)
  list(draws = draws, n_ok = sum(is.finite(draws)), errors = as.list(sort(table(kind), decreasing = TRUE)))
}

# The rmst_difference entry of the estimates (NULL with fewer than two finite draws) and the warnings to add.
rmst_boot_estimate <- function(est, bb, B, level, label, basis, note) {
  warns <- character()
  if (bb$n_ok < B)
    warns <- sprintf("%s bootstrap: %d of %d resamples failed and are left out of the RMST SE (%s)", label, B - bb$n_ok, B,
                     if (length(bb$errors)) paste(sprintf("%s: %d", names(bb$errors), unlist(bb$errors)), collapse = "; ") else "no finite estimate")
  if (bb$n_ok < 2 || !is.finite(est))
    return(list(entry = NULL, warnings = c(warns, sprintf("%s: fewer than two bootstrap resamples gave an RMST difference; it is not reported as an estimate", label))))
  se <- stats::sd(bb$draws, na.rm = TRUE)
  z <- stats::qnorm(1 - (1 - level) / 2)
  list(entry = list(estimate = est, se = se,
                    se_method = sprintf("bootstrap SD, %d of %d resamples fitted (current treated, current controls and external controls resampled separately; the whole fit, weights included, redone in each)", bb$n_ok, B),
                    interval = list(type = "wald_confidence", level = level, lower = est - z * se, upper = est + z * se),
                    basis = basis, note = note),
       warnings = warns)
}

# One-sided Wald z-tests of the decision rules on the quantities with an estimate and an SE.
wald_rule_decisions <- function(estimates, rules, label) {
  fdec <- list(); warns <- character()
  for (rl in rules) {
    e <- estimates[[rl$quantity]]
    if (is.null(e)) {
      warns <- c(warns, sprintf("%s reports %s with a standard error: decision rule '%s' on %s not evaluated", label,
                                paste(names(estimates), collapse = " and "), rl$name, rl$quantity))
      next
    }
    if (isFALSE(e$estimable)) {
      warns <- c(warns, sprintf("%s: decision rule '%s' on %s not evaluated, the %s is not estimable on these data (no conclusion)",
                                label, rl$name, rl$quantity, rl$quantity))
      next
    }
    zz <- (e$estimate - rl$threshold) / e$se
    p <- if (identical(rl$direction, "greater")) stats::pnorm(zz, lower.tail = FALSE) else stats::pnorm(zz)
    fdec[[length(fdec) + 1]] <- list(name = rl$name, quantity = rl$quantity, direction = rl$direction, threshold = rl$threshold,
                                     p_value = p, statistic = zz, test = "one-sided Wald z-test")
  }
  list(decisions = fdec, warnings = warns)
}
