# Case-weighted power prior (Kwiatkowski et al. 2024, Biometrics 80(2):ujae019) as a function.
#
# Same algorithm as the authors' supplement scripts (supplement_2023-12-31/02A1-fit-initial-models.R and
# 02-full-sims.R), same order of random draws, with three changes:
#   1. covariate names and the two cut points are arguments (the authors hard-code age, sex2 and the medians);
#   2. censoring = "last_row" (default) counts a censoring only on each patient's last row of the split data.
#      censoring = "authors" keeps the authors' `1 - nu` on every split row, which also counts every patient still at
#      risk at the censoring cut point as censored in interval 1;
#   3. a guard for censoring intervals with no external censoring (see cens_fit below).
# With censoring = "authors" the output equals the authors' script draw for draw (runs/1).
# Still two intervals only, as in the authors' code ("only works if n.seg == 3" in 02-full-sims.R).

suppressPackageStartupMessages({ library(survival); library(MASS); library(ks); library(hesim) })

# authors' shrinkage (01B) and discount
rotate3 <- function(x, p) 2^(p - 1) * sign(x - 0.5) * abs(x - 0.5)^p + 0.5
g_disc  <- function(x, q) 1 / (1 + exp(-(200 * (x - q))))

# Box's p-value as the authors compute it: KDE of the predictive draws y (log scale), share of draws whose density is
# at or below the density at the observed y_obs
box_p <- function(y, y_obs) {
  fh <- kde(y)
  mean(predict(fh, x = y) <= predict(fh, x = y_obs))
}

# x'b computed as in the authors' code (matrix product), so the rates agree to the last bit
xb <- function(x, b) drop(as.matrix(x) %*% as.matrix(b))

split2 <- function(d, cut) {
  s <- survSplit(d, cut = c(0, cut), end = "t", start = "t0", event = "nu", episode = "interval")
  s$interval <- factor(s$interval - 1, levels = 1:2)
  s$expo <- s$t - s$t0
  s
}

# Censoring model for the external controls on its own partition (0, kappa], (kappa, Inf).
# Returns the coefficient mean and vcov for interval1, interval2.
# Guard: if one interval has no external censoring, its log-rate has no finite MLE (the glm goes to about -22
# with a huge SE and the draws break the KDE). Then one rate is fitted for both intervals. With no external
# censoring at all the predictive has no censoring (rate 0).
cens_fit <- function(sc, censoring) {
  y <- if (censoring == "authors") 1 - sc$nu else (sc$nu == 0) * sc$last
  n_c <- tapply(y, sc$interval, sum)
  nm <- c("interval1", "interval2")
  if (sum(n_c) == 0) {
    warning("no external censoring: predictive censoring rate set to 0")
    return(list(coef = setNames(c(-Inf, -Inf), nm), vcov = matrix(0, 2, 2, dimnames = list(nm, nm)), none = TRUE,
                n_cens = n_c, pooled = FALSE))
  }
  if (any(n_c == 0)) {
    warning("an external censoring interval has no censoring: one censoring rate used for both intervals")
    f <- glm(y ~ offset(log(expo)), family = poisson(link = "log"), data = sc)
    b <- unname(coef(f)); v <- unname(vcov(f))[1, 1]
    return(list(coef = setNames(c(b, b), nm), vcov = matrix(v, 2, 2, dimnames = list(nm, nm)), none = FALSE,
                n_cens = n_c, pooled = TRUE))
  }
  f <- glm(y ~ interval + offset(log(expo)) - 1, family = poisson(link = "log"), data = sc)
  b <- coef(f); names(b) <- nm
  v <- vcov(f); dimnames(v) <- list(nm, nm)
  list(coef = b, vcov = v, none = FALSE, n_cens = n_c, pooled = FALSE)
}

# data: one row per patient with columns t (time), nu (1 = event), treat, external (1 = external control) and the
#   covariates. Trial patients may be censored; the authors' simulations have none.
# cut, cut_cen: event and censoring cut points; default as the authors: median of all event times and median of the
#   external censoring times.
# n_imp, n_a0: the authors' idx_n and idx_a0_n; n_draws: predictive draws per row.
# weights: named list; a number = fixed a0 for every external row, "a0" = raw case weights, c(p, t) = rotate3(a0, p)
#   times the discount g(2 mean(a0), t).
cwpp <- function(data, covariates, cut = NULL, cut_cen = NULL, censoring = c("last_row", "authors"),
                 n_imp = 1, n_a0 = 1, n_draws = 1e4,
                 weights = list(a0 = "a0", "0" = 0, "0.25" = 0.25, "0.5" = 0.5, "0.75" = 0.75, "1" = 1,
                                "p3.0_t_0.990" = c(3, 0.99), "p3.0_t_0.000" = c(3, 0))) {
  censoring <- match.arg(censoring)
  d <- as.data.frame(data)[, c("t", "nu", "treat", "external", covariates)]
  d$id <- seq_len(nrow(d))
  cov <- covariates; int <- c("interval1", "interval2")

  # events: split at tau, PWE Poisson fits (external without treat, trial with treat)
  tau <- if (is.null(cut)) median(d$t[d$nu == 1]) else cut
  s <- split2(d, tau)
  f2  <- as.formula(paste("nu ~ treat +", paste(cov, collapse = " + "), "+ interval + offset(log(expo)) - 1"))
  f2n <- as.formula(paste("nu ~", paste(cov, collapse = " + "), "+ interval + offset(log(expo)) - 1"))
  fit_ext <- glm(f2n, family = poisson(link = "log"), data = s[s$external == 1, ])
  fit_rct <- glm(f2, family = poisson(link = "log"), data = s[s$external == 0, ])

  # censoring: split at kappa, external rows only
  cens_ext <- d$t[d$nu == 0 & d$external == 1]
  kappa <- if (!is.null(cut_cen)) cut_cen else if (length(cens_ext)) median(cens_ext) else tau
  sc <- split2(d, kappa)
  sc$last <- !duplicated(sc$id, fromLast = TRUE)
  cf <- cens_fit(sc[sc$external == 1, ], censoring)
  s$interval.cen <- 1 + as.numeric(kappa > tau)

  b_ext <- coef(fit_ext)[c(cov, int)]; V_ext <- vcov(fit_ext)[c(cov, int), c(cov, int)]
  b_rct <- coef(fit_rct)[c(cov, int)]; V_rct <- vcov(fit_rct)[c(cov, int), c(cov, int)]
  draw_theta <- function() if (cf$none) cf$coef else mvrnorm(1, cf$coef, cf$vcov)
  ext <- which(s$external == 1)
  a0_all <- matrix(NA, length(ext), n_imp)

  for (k in seq_len(n_imp)) {
    lambda <- mvrnorm(1, b_ext, V_ext)
    theta <- draw_theta()
    si <- s
    # external rows that reach tau alive: impute the rest of the time (event or censoring) after tau
    for (i in ext) {
      if (si$nu[i] == 0 & si$interval[i] == 1 & si$expo[i] == tau) {
        tt <- rexp(1, rate = exp(xb(si[i, cov], lambda[cov]) + lambda["interval1"]))
        tc <- if (cf$none) Inf else rexp(1, rate = exp(theta[paste0("interval", si$interval.cen[i])]))
        si$expo[i] <- tau + min(tt, tc)
        si$nu[i] <- as.numeric(min(tt, tc) == tt)
      }
    }
    h <- si[ext, ]
    bp <- matrix(NA, nrow(h), n_a0)
    for (m in seq_len(n_a0)) {
      lambda <- mvrnorm(1, b_rct, V_rct)
      theta <- draw_theta()
      theta[theta > 0] <- min(theta)  # authors: keep censoring log-rates <= 0
      for (i in seq_len(nrow(h))) {
        j <- as.integer(as.character(h$interval[i]))
        tp <- rexp(n_draws, rate = exp(xb(h[i, cov], lambda[cov]) + lambda[paste0("interval", j)]))
        cp <- if (cf$none) rep(Inf, n_draws) else if (j == 1) {
          if (kappa >= tau) rexp(n_draws, rate = exp(theta["interval1"]))
          else rpwexp(n_draws, time = c(0, kappa), rate = exp(theta))
        } else {
          if (tau >= kappa) rexp(n_draws, rate = exp(theta["interval2"]))
          else rpwexp(n_draws, time = c(0, kappa - tau), rate = exp(theta))
        }
        bp[i, m] <- box_p(log(pmin(tp, cp)), log(h$expo[i]))
      }
    }
    a0 <- rowMeans(bp)
    a0[a0 == 0] <- 1e-6
    a0_all[, k] <- a0
  }
  a0 <- rowMeans(a0_all)

  # final weighted PWE fits
  res <- lapply(names(weights), function(nm) {
    w <- weights[[nm]]
    wx <- if (identical(w, "a0")) a0 else if (length(w) == 2) rotate3(a0, w[1]) * g_disc(2 * mean(a0_all), w[2]) else rep(w, length(ext))
    sw <- s; sw$wt <- 1; sw$wt[ext] <- wx
    f <- suppressWarnings(glm(f2, family = poisson(link = "log"), data = sw, weights = wt))
    b <- unname(coef(f)["treat"]); se <- summary(f)$coefficients["treat", 2]
    data.frame(weight = nm, logHR = b, se = se, HR = exp(b), lower = exp(b) * exp(-qnorm(0.975) * se),
               upper = exp(b) * exp(qnorm(0.975) * se))
  })
  list(fits = do.call(rbind, res), a0 = a0, a0_draws = a0_all, split = s, tau = tau, kappa = kappa,
       cens = cf[c("coef", "n_cens", "pooled", "none")], censoring = censoring)
}
