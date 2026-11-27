# B10 / Gao et al. (ICML 2025) Section 4 simulation, Settings One-Three.
# Data generation follows the paper's Table 1 and the package README "Example 2" (the authors' own generator).
# Not stated in the paper and taken from the README: N_1 = 500 treated, the censoring model exp(0.1 1'X), a fresh U in the
# Setting Two hazard. The time grid k_grid = 1:2 (tau = 2) is ours; srEC_Surv's RMST is the trapezoid rule on c(0, k_grid).
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(survival) })

gen_data <- function(setting, N0, N1 = 500, NE = 500, p = 3, beta_C = 1, eta_A = -0.5, shared_U = FALSE) {
  N <- N1 + N0 + NE
  X <- matrix(rnorm(N * p), N, p, dimnames = list(NULL, paste0("X", 1:p)))
  U <- rnorm(N)
  lin_R <- drop(X %*% rep(1, p)) + if (setting == 2) U else 0
  aR <- uniroot(function(a0) mean(plogis(a0 + lin_R)) * N - (N1 + N0), c(-15, 15))$root
  R <- rbinom(N, 1, plogis(aR + lin_R))
  XR <- X[R == 1, , drop = FALSE]; XE <- X[R == 0, , drop = FALSE]
  lin_A <- drop(XR %*% rep(1, p))
  aA <- uniroot(function(a0) mean(plogis(a0 + lin_A)) * nrow(XR) - N1, c(-15, 15))$root
  A <- rbinom(nrow(XR), 1, plogis(aA + lin_A))
  # event hazards (exponential), Table 1
  # Setting Two: shared_U = FALSE (default) draws a fresh U for the hazard, as the package README's generator does (f.X
  # draws its own U); it reproduces the paper's ACW bias, while sharing the selection U (TRUE, one reading of Table 1)
  # gives almost no outcome drift (pilot: 93% of external controls borrowed). See CHECK.md.
  UR <- if (shared_U) U[R == 1] else rnorm(sum(R == 1)); UE <- if (shared_U) U[R == 0] else rnorm(sum(R == 0))
  hR <- exp(eta_A * A - 0.2 * drop(XR %*% rep(1, p)) + if (setting == 2) 3 * UR else 0)
  extraE <- switch(setting,
                   `1` = 0,
                   `2` = 3 * (UE + 1),
                   `3` = 3 * sample(c(0, 5), nrow(XE), replace = TRUE))
  hE <- exp(-0.2 * drop(XE %*% rep(1, p)) + extraE)
  # censoring hazard exp(0.1 1'X - beta_C): the paper writes + beta_C but says beta_C = 1 gives about 40% censoring, which only
  # the minus sign reproduces (with + beta_C the rate is about 80%); see CHECK.md
  cR <- exp(0.1 * drop(XR %*% rep(1, p)) - beta_C); cE <- exp(0.1 * drop(XE %*% rep(1, p)) - beta_C)
  tR <- rexp(nrow(XR), hR); tE <- rexp(nrow(XE), hE); ccR <- rexp(nrow(XR), cR); ccE <- rexp(nrow(XE), cE)
  list(data_rt = data.frame(Y = pmin(tR, ccR), D = as.numeric(tR <= ccR), XR, A = A),
       data_ec = data.frame(Y = pmin(tE, ccE), D = as.numeric(tE <= ccE), XE))
}

# true RMST difference at tau in the trial population (R = 1), by Monte Carlo over the selected covariates
true_theta <- function(setting, N0, N1 = 500, NE = 500, p = 3, tau = 2, eta_A = -0.5, M = 2e6) {
  N <- N1 + N0 + NE
  X <- matrix(rnorm(M * p), M, p); U <- rnorm(M)
  lin_R <- drop(X %*% rep(1, p)) + if (setting == 2) U else 0
  aR <- uniroot(function(a0) mean(plogis(a0 + lin_R[1:2e5])) * N - (N1 + N0), c(-15, 15))$root
  w <- plogis(aR + lin_R)                       # selection weights: trial population
  base <- -0.2 * drop(X %*% rep(1, p)) + if (setting == 2) 3 * U else 0
  rmst <- function(h) (1 - exp(-tau * h)) / h
  sum(w * (rmst(exp(eta_A + base)) - rmst(exp(base)))) / sum(w)
}

fit_one <- function(dat, k_grid = 1:2) {
  out <- suppressWarnings(suppressMessages(srEC_Surv(data_rt = dat$data_rt, data_ec = dat$data_ec, k_grid = k_grid,
    X.pred.R = c("X1", "X2", "X3"), X.pred.A = c("X1", "X2", "X3"),
    X.pred.c = c("X1", "X2", "X3"), X.pred.f = c("A", "X1", "X2", "X3"))))
  last <- function(o) unname(o$est[nrow(o$est), "RMST"])
  c(aipw = last(out$aipcw.RCT), acw = last(out$aipcw), adapt = last(out$aipcw_lasso),
    n_borrowed = length(out$subset.idx), n_ec = nrow(dat$data_ec))
}

# truth on the package's scale: srEC_Surv reports the trapezoid rule on c(0, k_grid) applied to the marginal survival
# curves of the trial population, so the bias is measured against the same functional of the true curves
true_theta_grid <- function(setting, N0, k_grid = 1:2, N1 = 500, NE = 500, p = 3, eta_A = -0.5, M = 2e6, shared_U = FALSE) {
  N <- N1 + N0 + NE
  X <- matrix(rnorm(M * p), M, p); U <- rnorm(M)
  lin_R <- drop(X %*% rep(1, p)) + if (setting == 2) U else 0
  aR <- uniroot(function(a0) mean(plogis(a0 + lin_R[1:2e5])) * N - (N1 + N0), c(-15, 15))$root
  w <- plogis(aR + lin_R); w <- w / sum(w)
  Uh <- if (shared_U) U else rnorm(M)
  base <- -0.2 * drop(X %*% rep(1, p)) + if (setting == 2) 3 * Uh else 0
  g <- c(0, k_grid); h <- mean(diff(g))
  S <- function(lin) vapply(g, function(t) sum(w * exp(-t * exp(lin))), 0)
  trap <- function(s) sum((head(s, -1) + tail(s, -1)) / 2) * h
  c(trapezoid = trap(S(eta_A + base)) - trap(S(base)), exact = true_theta(setting, N0, N1, NE, p, tau = max(k_grid), eta_A, M))
}
