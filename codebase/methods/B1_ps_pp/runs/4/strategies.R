# The three strategies of Wang et al. (2019) on one data set (single arm), with psrwe 3.2-2:
#  - no stratification: psrwe_est(nstrata = 1), alpha = min(1, A / N0) after trimming;
#  - fixed proportion: 5 strata, a_s = min(1, A r_s / sum(r) / n0_s);
#  - fully Bayesian: 5 strata, v ~ Dirichlet(r / sum(r)) (psrwe prior_type "random"), psrwe_powerp's Stan model.
# The first two have closed-form stratum posteriors (runs/1 checks them against psrwe's Stan fits), so they are computed
# directly here: exact posterior means, 95% intervals from 20,000 draws of theta = sum_s w_s theta_s, w_s = n_s1 / N1.
NDRAW <- 20000
strata_data <- function(b) {
  bd <- b$data; bd <- bd[!is.na(bd[["_strata_"]]), ]; s <- as.integer(bd[["_strata_"]])
  lapply(seq_len(nlevels(bd[["_strata_"]])), function(k) list(y1 = bd$y[s == k & bd[["_grp_"]] == 1], y0 = bd$y[s == k & bd[["_grp_"]] == 0]))
}
# continuous stratum posterior (powerps.stan): theta | tau normal; tau's marginal on a log grid (see common.R post_cont)
cont_draws <- function(y, m0, v0, nd) {
  n <- length(y); yb <- mean(y); ssw <- sum((y - yb)^2)
  lp <- function(t) dcauchy(t, 0, 2.5, log = TRUE) + (1 - n) * log(t) - ssw / (2 * t^2) + dnorm(m0, yb, sqrt(v0 + t^2 / n), log = TRUE)
  g0 <- exp(seq(log(1e-3), log(1e4), length.out = 2001)); l0 <- lp(g0); r <- range(g0[l0 - max(l0) > -40])
  g <- exp(seq(log(r[1]), log(r[2]), length.out = 4001)); lg <- lp(g) + log(g)          # density in log tau
  pw <- exp(lg - max(lg)); pw <- pw / sum(pw)
  P <- 1 / v0 + n / g^2; m <- (m0 / v0 + n * yb / g^2) / P
  idx <- sample.int(length(g), nd, replace = TRUE, prob = pw)
  list(mean = sum(pw * m), draws = rnorm(nd, m[idx], sqrt(1 / P[idx])))
}
fast_post <- function(b, outcome) {
  st <- strata_data(b); a <- b$Borrow$Alpha; w <- b$Borrow$N_Current / sum(b$Borrow$N_Current)
  dr <- 0; mu <- 0
  for (k in seq_along(st)) {
    y1 <- st[[k]]$y1; y0 <- st[[k]]$y0
    if (outcome == "binary") {
      al <- 1 + a[k] * sum(y0) + sum(y1); be <- 1 + a[k] * sum(1 - y0) + sum(1 - y1)
      m <- al / (al + be); x <- rbeta(NDRAW, al, be)
    } else {
      cd <- if (a[k] > 0) cont_draws(y1, mean(y0), var(y0) / (a[k] * length(y0)), NDRAW) else cont_draws(y1, 0, 1e6, NDRAW)
      m <- cd$mean; x <- cd$draws
    }
    mu <- mu + w[k] * m; dr <- dr + w[k] * x
  }
  c(mean = mu, lo = unname(quantile(dr, 0.025)), hi = unname(quantile(dr, 0.975)))
}
fb_post <- function(b, outcome) {
  f <- psrwe_powerp(b, v_outcome = "y", outcome_type = outcome, prior_type = "random", chains = 1, iter = 2000, warmup = 1000, refresh = 0)
  th <- rstan::extract(f$stan_rst$ctl_post, "theta")$theta
  c(mean = mean(th), lo = unname(quantile(th, 0.025)), hi = unname(quantile(th, 0.975)), rhat = unname(rstan::summary(f$stan_rst$ctl_post, pars = "theta")$summary[, "Rhat"]))
}
analyse <- function(d, outcome, As, p) {
  covs <- paste0("X", 1:p)
  ps5 <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, ps_method = "logistic", nstrata = 5, trim_ab = "both")   # linear terms
  ps1 <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, ps_method = "logistic", nstrata = 1, trim_ab = "both")
  out <- NULL
  for (A in As) {
    b5 <- psrwe_borrow(ps5, total_borrow = A, method = "distance"); b1 <- psrwe_borrow(ps1, total_borrow = A, method = "distance")
    fb <- tryCatch(fb_post(b5, outcome), error = function(e) c(mean = NA, lo = NA, hi = NA, rhat = NA))
    out <- rbind(out, data.frame(A = A, strategy = c("no_stratification", "fully_bayesian", "fixed_proportion"),
      rbind(fast_post(b1, outcome), fb[1:3], fast_post(b5, outcome)), rhat = c(NA, fb[["rhat"]], NA),
      n0_trimmed = sum(!is.na(ps5$data[["_strata_"]]) & ps5$data[["_grp_"]] == 0)))
  }
  out
}
