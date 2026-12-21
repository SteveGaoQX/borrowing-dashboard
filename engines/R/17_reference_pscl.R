# Independent base-R implementation of PSCL (binary or continuous outcome): the oracle of the PSCL validation tests.
# Written from the method (Chen et al. 2020) and the psrwe 3.2 documentation of its choices; it calls no psrwe code.
#
#   1. PS = P(current trial | x) from a main-effects logistic regression on all participants.
#   2. Strata: S quantile intervals (c_{k-1}, c_k] of the PS of all current participants (Chen et al. 2020; psrwe
#      stra_ctl_only = FALSE), or of the current controls only with stra_ctl_only = TRUE (psrwe's default). External
#      controls outside (c_0, c_S] are trimmed; current participants outside it go to the first / last stratum.
#   3. Overlap per stratum: overlapping coefficient of the PS densities of current and external controls
#      (kernel density, bandwidth "nrd"); a stratum with fewer than min_n0 external controls gets overlap 0.
#   4. Allocation of the total borrowing A in proportion to the overlap, r_s / sum(r);
#      N_borrow,s = min(n_ext,s, A * proportion_s), lambda_s = N_borrow,s / n_ext,s.
#   5. Control rate in stratum s: maximiser of the composite likelihood L_cur * L_ext^lambda_s, i.e.
#      (n_1 ybar_1 + N_borrow ybar_0) / (n_1 + N_borrow). Jackknife SE leaves out each current and each external
#      control once with N_borrow fixed; without borrowing the binomial Wald SE (binary) or the sample sd / sqrt(n)
#      (continuous) is used. psrwe's composite-likelihood maximiser is this closed form for both outcome types (its
#      rwe_cl() returns the weighted mean unless equal_sd = FALSE, which the engine never sets).
#   6. Overall estimates: stratum estimates weighted by current-control counts (control), current-treatment counts
#      (treatment), current counts (effect); SE = sqrt(sum w_s^2 se_s^2); Wald interval.
# `ovl` overrides step 3 so that the remaining steps can be checked exactly against psrwe.

ovl_density <- function(p0, p1) {
  p <- c(p0, p1)
  if (length(unique(p)) <= 10) {  # discrete PS (few covariate patterns): overlap of the two empirical pmfs
    lev <- sort(unique(p))
    return(sum(pmin(table(factor(p0, lev)) / length(p0), table(factor(p1, lev)) / length(p1))))
  }
  from <- max(0, min(p) - 0.001); to <- min(1, max(p) + 0.001)
  d0 <- stats::density(p0, bw = "nrd", from = from, to = to, n = 2^13)
  d1 <- stats::density(p1, bw = "nrd", from = from, to = to, n = 2^13)
  m <- pmin(d0$y, d1$y)
  sum((m[-1] + m[-length(m)]) / 2 * diff(d0$x))
}

pscl_reference <- function(frame, covs, n_strata = 5, total_borrow, allocation = "distance", level = 0.95, min_n0 = 10,
                           ovl = NULL, outcome_type = c("binary", "continuous"), stra_ctl_only = FALSE) {
  if (!identical(allocation, "distance")) stop("pscl_reference: only allocation = 'distance' is implemented")
  outcome_type <- match.arg(outcome_type)
  se_wald <- function(y1) if (outcome_type == "continuous") stats::sd(y1) / sqrt(length(y1)) else { th <- mean(y1); sqrt(th * (1 - th) / length(y1)) }
  S <- n_strata
  ps <- stats::glm(stats::reformulate(covs, "grp"), family = stats::binomial(), data = frame)$fitted.values
  cur <- frame$grp == 1; ctl <- frame$arm == "control"; ext <- !cur
  cuts <- stats::quantile(ps[if (stra_ctl_only) cur & ctl else cur], seq(0, 1, length.out = S + 1), names = FALSE)
  st <- rep(NA_integer_, length(ps))
  for (k in seq_len(S)) st[ps > cuts[k] & ps <= cuts[k + 1]] <- k
  st[cur & ps <= cuts[1]] <- 1L
  st[cur & ps > cuts[S + 1]] <- S
  y <- frame$y
  tab <- lapply(seq_len(S), function(k) {
    i_cc <- which(cur & ctl & st %in% k); i_ct <- which(cur & !ctl & st %in% k); i_e <- which(ext & st %in% k)
    r <- if (!is.null(ovl)) ovl[k] else if (length(i_e) < min_n0) 0 else ovl_density(ps[i_e], ps[i_cc])
    list(i_cc = i_cc, i_ct = i_ct, i_e = i_e, ovl = r)
  })
  r <- vapply(tab, `[[`, numeric(1), "ovl")
  n_e <- vapply(tab, function(t) length(t$i_e), numeric(1))
  prop <- r / sum(r)
  nb <- pmin(n_e, total_borrow * prop)
  ctl_s <- t(vapply(seq_len(S), function(k) {
    y1 <- y[tab[[k]]$i_cc]; y0 <- y[tab[[k]]$i_e]; n1 <- length(y1); n0 <- length(y0); b <- nb[k]
    if (b == 0 || n0 == 0) return(c(mean(y1), se_wald(y1)))
    th <- (sum(y1) + b * mean(y0)) / (n1 + b)
    loo_cur <- (sum(y1) - y1 + b * mean(y0)) / (n1 - 1 + b)               # leave out one current control
    loo_ext <- (sum(y1) + b * (sum(y0) - y0) / (n0 - 1)) / (n1 + b)       # leave out one external control
    jk <- c(loo_cur, loo_ext); m <- length(jk)
    c(th, sqrt((m - 1) / m * sum((jk - th)^2)))
  }, numeric(2)))
  trt_s <- t(vapply(seq_len(S), function(k) {
    y1 <- y[tab[[k]]$i_ct]; c(mean(y1), se_wald(y1))
  }, numeric(2)))
  n_cc <- vapply(tab, function(t) length(t$i_cc), numeric(1)); n_ct <- vapply(tab, function(t) length(t$i_ct), numeric(1))
  z <- stats::qnorm(1 - (1 - level) / 2)
  combine <- function(est, se, w) {
    w <- w / sum(w); e <- sum(w * est); s <- sqrt(sum(w^2 * se^2))
    list(estimate = e, se = s, lower = e - z * s, upper = e + z * s)
  }
  q <- if (outcome_type == "continuous") c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  out <- list(ps = ps, stratum = st, cuts = cuts,
       strata = data.frame(stratum = seq_len(S), n_external = n_e, n_current_control = n_cc, n_current_treatment = n_ct,
                           overlap = r, proportion = prop, n_borrow = nb, lambda = nb / n_e,
                           external = vapply(tab, function(t) if (length(t$i_e)) mean(y[t$i_e]) else NA_real_, numeric(1)),
                           control = ctl_s[, 1], control_se = ctl_s[, 2], treatment = trt_s[, 1], treatment_se = trt_s[, 2]),
       n_trimmed = sum(ext & is.na(st)))
  out[[q[1]]] <- combine(ctl_s[, 1], ctl_s[, 2], n_cc)
  out[[q[2]]] <- combine(trt_s[, 1], trt_s[, 2], n_ct)
  out[[q[3]]] <- combine(trt_s[, 1] - ctl_s[, 1], sqrt(trt_s[, 2]^2 + ctl_s[, 2]^2), n_cc + n_ct)
  out
}
