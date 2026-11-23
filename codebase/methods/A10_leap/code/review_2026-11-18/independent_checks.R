# Review of Jiayue's LEAP validation (PR 4, merged as 8591c3e), 2026-11-18. Independent checks in base R only
# (no hdbayes, no Stan, nothing from her scripts).
# Usage: Rscript independent_checks.R codebase/methods/A10_leap/code/jiayue_validation <new output dir>
# Run on a MacBook (R 4.5.1), about 2.5 minutes; the saved result is independent_checks.csv next to this file
# (z = difference divided by the combined Monte Carlo standard error of her fit and of this recomputation).
#  1. Regenerate both data sets from the stated seeds and compare with her input tables.
#  2. Posterior means of the two non-mixture reference models (full pooling, no borrowing), computed another way:
#       continuous: beta integrated analytically, variance on a plain grid;  binary: importance sampling around the mode.
#  3. The unrestricted LEAP posterior itself (K = 2), written from Alt et al. 2024 eq. (1) + current likelihood,
#     sampled with an adaptive random-walk Metropolis on the marginal (class labels summed out) posterior.
args <- commandArgs(trailingOnly = TRUE); her <- args[1]; out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
num <- function(x) as.numeric(x)
res <- list()
add <- function(...) res[[length(res) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)

## ---- 1. data -----------------------------------------------------------------------------------------------------
set.seed(20261019)
mk <- function(n, treat, shift = rep(0, n)) { x <- rnorm(n); eta <- -1 + 0.8 * x + 0.5 * treat + shift
  data.frame(y = rbinom(n, 1, plogis(eta)), treat = treat, x = x) }
bc <- mk(60, rep(c(0, 1), each = 30)); bsh <- rbinom(230, 1, 0.3); bh <- mk(230, rep(0, 230), shift = 1.5 * bsh)
hb <- read.csv(file.path(her, "input.csv"))
hbc <- hb[hb$cohort == "current", ]; hbh <- hb[hb$cohort == "historical", ]
cat("binary input: y identical", identical(as.numeric(c(bc$y, bh$y)), num(c(hbc$y, hbh$y))),
    "| treat identical", identical(as.numeric(c(bc$treat, bh$treat)), num(c(hbc$treat, hbh$treat))),
    "| max |x diff|", max(abs(c(bc$x, bh$x) - c(hbc$x, hbh$x))),
    "| shifted identical", identical(as.numeric(bsh), num(hbh$simulated_shifted)),
    "| realized exchangeable fraction", 1 - mean(bsh), "\n")
set.seed(20261116)
mkc <- function(n, treat, shift = rep(0, n)) { x <- rnorm(n); data.frame(y = rnorm(n, -1 + .8 * x + .5 * treat + shift, 1), treat = treat, x = x) }
cc <- mkc(100, rep(c(0, 1), each = 50)); csh <- rbinom(200, 1, .3); ch <- mkc(200, rep(0, 200), 2 * csh)
hc <- read.csv(file.path(her, "continuous_input.csv"))
hcc <- hc[hc$cohort == "current", ]; hch <- hc[hc$cohort == "historical", ]
cat("continuous input: max |y diff|", max(abs(c(cc$y, ch$y) - c(hcc$y, hch$y))), "| max |x diff|", max(abs(c(cc$x, ch$x) - c(hcc$x, hch$x))),
    "| shifted identical", identical(as.numeric(csh), num(hch$simulated_shifted)),
    "| realized exchangeable fraction", 1 - mean(csh), "\n")
# from here on use HER tables as the data, so every later difference is about the posterior, not the data
bc <- hbc[, c("y", "treat", "x")]; bh <- hbh[, c("y", "treat", "x")]; cc <- hcc[, c("y", "treat", "x")]; ch <- hch[, c("y", "treat", "x")]
X <- function(d) cbind(1, d$treat, d$x)
hf <- read.csv(file.path(her, "fits.csv")); hcf <- read.csv(file.path(her, "continuous_fits.csv"))
getb <- function(tab, id, v) tab[tab$fit_id == id, paste0(v, c("_mean", "_sd", "_mcse"))]

## ---- 2a. continuous reference models: beta ~ N(0, 100 I), variance phi ~ half-normal(0, 10) --------------------------
cont_ref <- function(d) {
  Xm <- X(d); y <- d$y; n <- length(y); XtX <- crossprod(Xm); Xty <- crossprod(Xm, y); yty <- sum(y^2)
  phi <- seq(0.02, 8, length.out = 400001)            # plain grid on the variance itself (her code works on log variance)
  lw <- numeric(length(phi)); mu <- matrix(0, length(phi), 3)
  for (i in seq_along(phi)) {
    A <- XtX / phi[i] + diag(1 / 100, 3); R <- chol(A); b <- Xty / phi[i]; m <- backsolve(R, forwardsolve(t(R), b))
    lw[i] <- -n / 2 * log(phi[i]) - sum(log(diag(R))) - (yty / phi[i] - sum(b * m)) / 2 - phi[i]^2 / 200; mu[i, ] <- m
  }
  w <- exp(lw - max(lw)); w <- w / sum(w)
  c(intercept = sum(w * mu[, 1]), treat = sum(w * mu[, 2]), x = sum(w * mu[, 3]), variance = sum(w * phi), edge = max(w[c(1, length(w))]))
}
for (z in list(list("continuous_pooling", rbind(cc, ch)), list("continuous_no_borrow", cc))) {
  r <- cont_ref(z[[2]])
  for (v in c("intercept", "treat", "x", "variance")) { h <- getb(hcf, z[[1]], v)
    add(check = "reference model, my grid", endpoint = "continuous", fit = z[[1]], quantity = v, hers = h[[1]], mine = r[[v]],
        diff = h[[1]] - r[[v]], her_mcse = h[[3]], my_mcse = 0, z = (h[[1]] - r[[v]]) / h[[3]]) }
  cat(z[[1]], "grid weight at the grid ends:", r[["edge"]], "\n")
}
hq <- read.csv(file.path(her, "continuous_quadrature.csv"))
cat("her quadrature vs my grid, max abs difference:",
    max(abs(hq$reference_mean - c(cont_ref(rbind(cc, ch))[1:4], cont_ref(cc)[1:4]))), "\n")

## ---- 2b. binary reference models: logistic regression, beta ~ N(0, 100 I) ----------------------------------------------
logit_ref <- function(d, seed) {
  Xm <- X(d); y <- d$y
  lp <- function(b) { e <- drop(Xm %*% b); sum(y * e - log1p(exp(e))) - sum(b^2) / 200 }
  o <- optim(c(0, 0, 0), function(b) -lp(b), method = "BFGS", hessian = TRUE); V <- solve(o$hessian) * 1.5; L <- t(chol(V))
  set.seed(seed); nu <- 5; Bs <- list(); lws <- list()
  for (ch in 1:10) {                                                                                     # 10 x 100,000 draws
    N <- 1e5; zt <- matrix(rnorm(3 * N), 3) / rep(sqrt(rchisq(N, nu) / nu), each = 3); B <- o$par + L %*% zt   # multivariate t_5 proposal
    E <- crossprod(B, t(Xm)); ll <- drop(E %*% y) - rowSums(log1p(exp(E))) - colSums(B^2) / 200
    Bs[[ch]] <- B; lws[[ch]] <- ll + (nu + 3) / 2 * log1p(colSums(zt^2) / nu)
  }
  B <- do.call(cbind, Bs); lw <- unlist(lws); w <- exp(lw - max(lw)); w <- w / sum(w)
  m <- drop(B %*% w); se <- sapply(1:3, function(j) sqrt(sum(w^2 * (B[j, ] - m[j])^2)))
  list(mean = setNames(m, c("intercept", "treat", "x")), se = setNames(se, c("intercept", "treat", "x")), ess = 1 / sum(w^2))
}
for (z in list(list("pooling", rbind(bc, bh), 1), list("no_borrow", bc, 2))) {
  r <- logit_ref(z[[2]], z[[3]]); cat(z[[1]], "importance sampling effective size", round(r$ess), "\n")
  for (v in c("intercept", "treat", "x")) { h <- getb(hf, z[[1]], v)
    add(check = "reference model, my importance sampling", endpoint = "binary", fit = z[[1]], quantity = v, hers = h[[1]], mine = r$mean[[v]],
        diff = h[[1]] - r$mean[[v]], her_mcse = h[[3]], my_mcse = r$se[[v]], z = (h[[1]] - r$mean[[v]]) / sqrt(h[[3]]^2 + r$se[[v]]^2)) }
}

## ---- 3. unrestricted LEAP, K = 2, gamma ~ Uniform(0, 1) ----------------------------------------------------------------
# parameters: b1 (class 1 = current trial), b2 (class 2), [log phi1, log phi2], logit gamma
make_lp <- function(cur, hist, gaussian) {
  Xc <- X(cur); yc <- cur$y; Xh <- X(hist); yh <- hist$y
  function(th) {
    b1 <- th[1:3]; b2 <- th[4:6]
    if (gaussian) { p1 <- exp(th[7]); p2 <- exp(th[8]); lg <- th[9] } else lg <- th[7]
    lgam <- -log1p(exp(-lg)); l1mg <- -log1p(exp(lg))
    if (gaussian) {
      cur_ll <- sum(dnorm(yc, Xc %*% b1, sqrt(p1), log = TRUE))
      f1 <- dnorm(yh, Xh %*% b1, sqrt(p1), log = TRUE); f2 <- dnorm(yh, Xh %*% b2, sqrt(p2), log = TRUE)
      pri <- -(p1^2 + p2^2) / 200 + th[7] + th[8]               # half-normal(0, 10) on each variance + Jacobian of the log
    } else {
      e <- drop(Xc %*% b1); cur_ll <- sum(yc * e - log1p(exp(e)))
      e1 <- drop(Xh %*% b1); e2 <- drop(Xh %*% b2); f1 <- yh * e1 - log1p(exp(e1)); f2 <- yh * e2 - log1p(exp(e2)); pri <- 0
    }
    a <- lgam + f1; b <- l1mg + f2; m <- pmax(a, b)
    cur_ll + sum(m + log(exp(a - m) + exp(b - m))) - sum(th[1:6]^2) / 200 + pri + lgam + l1mg   # last two: uniform gamma on the logit scale
  }
}
am <- function(lp, init, n_iter, n_adapt, seed) {       # adaptive Metropolis; the proposal is frozen after n_adapt
  set.seed(seed); d <- length(init); th <- init; cur <- lp(th); S <- diag(0.01, d); mu <- th; sc <- 2.38^2 / d; L <- t(chol(S))
  keep <- matrix(NA_real_, n_iter - n_adapt, d); acc <- 0
  for (i in 1:n_iter) {
    pr <- th + drop(L %*% rnorm(d)); new <- lp(pr)
    if (is.finite(new) && log(runif(1)) < new - cur) { th <- pr; cur <- new; if (i > n_adapt) acc <- acc + 1 }
    if (i <= n_adapt) { g <- 1 / (i + 1); dm <- th - mu; mu <- mu + g * dm; S <- S + g * (tcrossprod(dm) - S)
      if (i %% 200 == 0 && i >= 2000) L <- t(chol(sc * S + diag(1e-8, d))) }
    else keep[i - n_adapt, ] <- th
  }
  attr(keep, "accept") <- acc / (n_iter - n_adapt); keep
}
summ <- function(chains, f) {                            # mean, sd, batch-means Monte Carlo SE, split R-hat
  v <- lapply(chains, f); all <- unlist(v); nb <- 50
  bm <- unlist(lapply(v, function(x) { k <- floor(length(x) / nb); colMeans(matrix(x[1:(k * nb)], k)) }))
  halves <- unlist(lapply(v, function(x) { h <- length(x) %/% 2; list(x[1:h], x[(h + 1):(2 * h)]) }), recursive = FALSE)
  W <- mean(sapply(halves, var)); n <- length(halves[[1]]); B <- n * var(sapply(halves, mean))
  c(mean = mean(all), sd = sd(all), mcse = sd(bm) / sqrt(length(bm)), rhat = sqrt(((n - 1) / n * W + B / n) / W))
}
run_leap <- function(cur, hist, gaussian, tag, her_tab, her_id, seed0) {
  lp <- make_lp(cur, hist, gaussian); d <- if (gaussian) 9 else 7
  f0 <- if (gaussian) lm(y ~ treat + x, cur) else glm(y ~ treat + x, binomial, cur)
  chains <- lapply(1:4, function(k) { set.seed(seed0 + k)
    init <- c(coef(f0) + rnorm(3, 0, .1), coef(f0) + c(1, 0, 0) + rnorm(3, 0, .3), if (gaussian) c(0, 0.5), qlogis(c(.3, .5, .7, .85)[k]))
    am(lp, init, 600000, 100000, seed0 + 10 + k) })
  cat(tag, "acceptance rates", round(sapply(chains, attr, "accept"), 3), "\n")
  q <- list(intercept = function(m) m[, 1], treat = function(m) m[, 2], x = function(m) m[, 3], gamma = function(m) plogis(m[, d]))
  if (gaussian) q$variance <- function(m) exp(m[, 7])
  for (v in names(q)) { s <- summ(chains, q[[v]]); h <- getb(her_tab, her_id, v)
    add(check = "unrestricted LEAP, my sampler", endpoint = tag, fit = her_id, quantity = v, hers = h[[1]], mine = s[["mean"]],
        diff = h[[1]] - s[["mean"]], her_mcse = h[[3]], my_mcse = s[["mcse"]], z = (h[[1]] - s[["mean"]]) / sqrt(h[[3]]^2 + s[["mcse"]]^2))
    cat(sprintf("  %-9s hers %.4f (sd %.4f)   mine %.4f (sd %.4f, mcse %.4f, split R-hat %.4f)\n", v, h[[1]], h[[2]], s[["mean"]], s[["sd"]], s[["mcse"]], s[["rhat"]])) }
  g <- unlist(lapply(chains, function(m) plogis(m[, d])))
  cat("  gamma quantiles 2.5/25/50/75/97.5%:", round(quantile(g, c(.025, .25, .5, .75, .975)), 3), "\n")
  invisible(chains)
}
t0 <- proc.time()
run_leap(bc, bh, FALSE, "binary", hf, "smoke_extended", 100)
run_leap(cc, ch, TRUE, "continuous", hcf, "continuous_free", 200)
cat("sampler time (s):", (proc.time() - t0)[["elapsed"]], "\n")
tab <- do.call(rbind, res); write.csv(tab, file.path(out, "independent_checks.csv"), row.names = FALSE)
print(format(tab, digits = 4), row.names = FALSE)
cat("largest |z|:", max(abs(tab$z)), "\n")
