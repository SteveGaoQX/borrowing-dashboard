# B5 runs/2: the pieces of cwpp() against closed forms and our own code, and the guard.
#   cd codebase/methods/B5_case_weighted_pp/runs/2 && Rscript run.R      (about a minute)
source("../common.R")
# glm's default stop (relative change in deviance < 1e-8) leaves up to about 5e-7 in the coefficients, so fits from
# cwpp() (default glm control, as the authors) are compared at 1e-6; with epsilon = 1e-14 glm agrees to 1e-10.
GLM_TOL <- 1e-6

# three data sets from the authors' generator: cell 18 (low censoring), cell 64 (high censoring), and cell 18 again with
# staggered entry (every patient followed for U(300, 1500) days at most), so the trial is censored too
dat <- list()
E <- cell_env(18); set.seed(23 * as.integer(mod(18, 800) * 500 + 1)); dat$low <- gen_data(E)$d
E <- cell_env(64); set.seed(23 * as.integer(mod(64, 800) * 500 + 1)); dat$high <- gen_data(E)$d
set.seed(7); d <- dat$low; fu <- runif(nrow(d), 300, 1500); d$nu[d$t > fu] <- 0; d$t <- pmin(d$t, fu); dat$staggered <- d

# 1. censoring model: Poisson MLE per interval = count / exposure
#    last row: count = external patients censored in the interval
#    authors:  same, plus every external patient who is still at risk at kappa (counted as censored in interval 1)
for (nm in names(dat)) for (rule in c("last_row", "authors")) {
  d <- dat[[nm]]; x <- d[d$external == 1, ]
  set.seed(1); m <- cwpp(d, COVS, censoring = rule, n_draws = 200)
  k <- m$kappa; stopifnot(!m$cens$pooled)
  n1 <- sum(x$nu == 0 & x$t <= k) + if (rule == "authors") sum(x$t > k) else 0
  n2 <- sum(x$nu == 0 & x$t > k)
  e1 <- sum(pmin(x$t, k)); e2 <- sum(pmax(x$t - k, 0))
  cmp(sprintf("censoring log-rates = log(count / exposure), %s data, %s", nm, rule), m$cens$coef, log(c(n1, n2) / c(e1, e2)), GLM_TOL)
  cmp(sprintf("censoring counts, %s data, %s", nm, rule), m$cens$n_cens, c(n1, n2), 0)
}

# 2. final weighted PWE fit: our own Newton-Raphson on the weighted Poisson log-likelihood
#    sum_i w_i (y_i eta_i - expo_i exp(eta_i)), eta = X beta; SE from the inverse of the weighted information
newton <- function(X, y, off, w) {
  b <- c(rep(0, ncol(X) - 2), log(sum(w * y) / sum(w * exp(off))), log(sum(w * y) / sum(w * exp(off))))
  for (it in 1:100) {
    mu <- exp(drop(X %*% b) + off)
    H <- crossprod(X, X * (w * mu)); st <- solve(H, crossprod(X, w * (y - mu)))
    b <- b + drop(st); if (max(abs(st)) < 1e-13) break
  }
  mu <- exp(drop(X %*% b) + off); H <- crossprod(X, X * (w * mu))
  list(b = b, se = sqrt(diag(solve(H))))
}
W <- list(a0 = "a0", "0" = 0, "1" = 1, trans = c(3, 0), disc = c(3, 0.99))
for (nm in names(dat)) {
  set.seed(2); m <- cwpp(dat[[nm]], COVS, n_draws = 2000, weights = W)
  s <- m$split; ext <- s$external == 1
  X <- cbind(treat = s$treat, as.matrix(s[, COVS]), interval1 = s$interval == 1, interval2 = s$interval == 2)
  disc <- rotate3(m$a0, 3) * g_disc(2 * mean(m$a0_draws), 0.99)
  for (wn in c("a0", "trans", "disc")) {
    wx <- switch(wn, a0 = m$a0, trans = rotate3(m$a0, 3) * g_disc(2 * mean(m$a0_draws), 0), disc = disc)
    w <- rep(1, nrow(s)); w[ext] <- wx
    nr <- newton(X, s$nu, log(s$expo), w)
    f <- m$fits[m$fits$weight == wn, ]
    cmp(sprintf("log-HR and SE, weights %s, %s data", wn, nm), c(f$logHR, f$se), c(nr$b[1], nr$se[1]), GLM_TOL)
    if (wn == "a0") {
      sw <- s; sw$w <- w
      tight <- suppressWarnings(glm(nu ~ treat + age + sex2 + interval + offset(log(expo)) - 1, family = poisson, data = sw,
                                    weights = w, control = glm.control(epsilon = 1e-14, maxit = 100)))
      cmp(sprintf("glm with epsilon 1e-14 vs Newton, weights a0, %s data", nm),
          c(coef(tight)["treat"], sqrt(vcov(tight)["treat", "treat"])), c(nr$b[1], nr$se[1]), 1e-10)
    }
  }
  f2 <- as.formula(paste("nu ~ treat +", paste(COVS, collapse = " + "), "+ interval + offset(log(expo)) - 1"))
  pool <- glm(f2, family = poisson, data = s); rct <- glm(f2, family = poisson, data = s[!ext, ])
  cmp(sprintf("a0 = 1 equals the unweighted pooled fit, %s data", nm), m$fits[m$fits$weight == "1", c("logHR", "se")],
      c(coef(pool)["treat"], sqrt(vcov(pool)["treat", "treat"])), 1e-10)
  cmp(sprintf("a0 = 0 equals the trial-only fit, %s data", nm), m$fits[m$fits$weight == "0", c("logHR", "se")],
      c(coef(rct)["treat"], sqrt(vcov(rct)["treat", "treat"])), 1e-10)
}

# 3. shrinkage: rotate3 is the paper's f_p(a) = 0.5 + sign(a - 0.5) |2 (a - 0.5)|^p / 2
a <- seq(0, 1, 0.001)
cmp("rotate3(a, p) = f_p(a), p = 1, 2, 3, 5", sapply(c(1, 2, 3, 5), function(p) rotate3(a, p)),
    sapply(c(1, 2, 3, 5), function(p) 0.5 + sign(a - 0.5) * abs(2 * (a - 0.5))^p / 2), 1e-15)

# 4. Box's p-value with ks::kde (box_p) against the exact one. Y = min(T, C), T ~ Exp(lam), C with rate th1 before kap
#    and th2 after (th1 = th2: exponential). Exact: the density of log Y on a fine grid, p = mass where it is <= the
#    density at the observed point.
dens_logy <- function(w, lam, th1, th2, kap) {
  y <- exp(w); H <- lam * y + th1 * pmin(y, kap) + th2 * pmax(y - kap, 0); h <- lam + ifelse(y < kap, th1, th2)
  h * exp(-H) * y
}
box_exact <- function(w0, ...) {
  g <- seq(-15, 15, length.out = 2e6) + log(1 / list(...)[[1]]); fg <- dens_logy(g, ...)
  sum(fg[fg <= dens_logy(w0, ...)]) * (g[2] - g[1])
}
rpred <- function(n, lam, th1, th2, kap) pmin(rexp(n, lam), if (th1 == th2) rexp(n, th1) else rpwexp(n, time = c(0, kap), rate = c(th1, th2)))
# rates per day as on the cell-18 data: external event rate 0.0021; censoring 0.00018 and 0.00019 per interval with the
# last-row count (about constant), 0.0027 and 0.00019 with the authors' count (14 times higher before kappa = 310)
CASES <- list(exponential = list(lam = 0.0021, th1 = 0.00019, th2 = 0.00019, kap = 310),
              piecewise = list(lam = 0.0021, th1 = 0.0027, th2 = 0.00019, kap = 310))
bp_info <- list()
for (cn in names(CASES)) {
  P <- CASES[[cn]]
  set.seed(3); ref <- log(do.call(rpred, c(list(n = 2e5), P)))
  w0 <- quantile(ref, c(0.005, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99))
  ex <- sapply(w0, function(w) do.call(box_exact, c(list(w0 = w), P)))
  fr <- do.call(dens_logy, c(list(w = ref), P))       # the exact values once more, by Monte Carlo with the true density
  cmp(sprintf("Box p, %s: exact (grid) vs 2e5 draws with the true density", cn), ex,
      sapply(w0, function(w) mean(fr <= do.call(dens_logy, c(list(w = w), P)))), 0.005)
  est <- sapply(1:50, function(s) { set.seed(100 + s); y <- log(do.call(rpred, c(list(n = 1e4), P))); sapply(w0, function(w) box_p(y, w)) })
  bias <- rowMeans(est) - ex; far <- ex <= 0.6
  cmp(sprintf("Box p, %s: KDE average over 50 draw sets vs exact, exact p <= 0.6 (%d points)", cn, sum(far)), rowMeans(est)[far], ex[far], 0.02)
  cmp(sprintf("Box p, %s: same, exact p > 0.6 (%d points)", cn, sum(!far)), rowMeans(est)[!far], ex[!far], 0.06)
  # under compatibility the weights should be uniform on (0, 1): observed points drawn from the predictive itself
  set.seed(4); obs <- log(do.call(rpred, c(list(n = 2000), P)))
  pu <- sapply(obs, function(w) box_p(log(do.call(rpred, c(list(n = 1e4), P))), w))
  cmp(sprintf("Box p, %s: mean over 2,000 compatible points = 0.5 (3 SE)", cn), mean(pu), 0.5, 3 * sqrt(1 / 12 / 2000))
  ks_p <- suppressWarnings(ks.test(pu, "punif")$p.value)   # ties: p-values on a 1e-4 grid
  yes(sprintf("Box p, %s: uniform on (0, 1), KS p-value %.2f > 0.01", cn, ks_p), ks_p > 0.01)
  bp_info[[cn]] <- list(params = P, exact = unname(round(ex, 4)), kde_average = unname(round(rowMeans(est), 4)),
                        kde_sd = unname(round(apply(est, 1, sd), 4)), worst_single = round(max(abs(est - ex)), 3))
}

# 5. guard. (a) No external censoring at or before the censoring cut point (Steve's case): the unguarded interval
#    glm has no finite MLE; cwpp warns and fits one rate. (b) No external censoring at all.
d <- dat$low; x <- d[d$external == 1, ]
kap <- min(x$t[x$nu == 0]) - 1
sc <- survSplit(x, cut = c(0, kap), end = "t", start = "t0", event = "nu", episode = "interval")
sc$interval <- factor(sc$interval - 1); sc$expo <- sc$t - sc$t0; sc$last <- !duplicated(sc$id, fromLast = TRUE)
raw <- suppressWarnings(glm(I((nu == 0) * last) ~ interval + offset(log(expo)) - 1, family = poisson, data = sc))
yes(sprintf("no censoring before the cut: unguarded interval-1 log-rate %.1f (SE %.0f), no finite MLE", coef(raw)[1], sqrt(vcov(raw)[1, 1])),
    coef(raw)[1] < -15)
set.seed(5); wa <- NULL
m <- withCallingHandlers(cwpp(d, COVS, cut_cen = kap), warning = function(w) { wa <<- conditionMessage(w); invokeRestart("muffleWarning") })
yes(paste("no censoring before the cut: cwpp warns:", wa), isTRUE(m$cens$pooled) && grepl("one censoring rate", wa))
cmp("no censoring before the cut: pooled log-rate = log(censored / exposure)", m$cens$coef,
    rep(log(sum(x$nu == 0) / sum(x$t)), 2), GLM_TOL)
yes("no censoring before the cut: weights in (0, 1] and finite HRs", all(m$a0 > 0 & m$a0 <= 1) && all(is.finite(m$fits$HR)))
d0 <- dat$low; d0$nu[d0$external == 1] <- 1
set.seed(6); wa <- NULL
m0 <- withCallingHandlers(cwpp(d0, COVS), warning = function(w) { wa <<- conditionMessage(w); invokeRestart("muffleWarning") })
yes(paste("no external censoring: cwpp warns:", wa), isTRUE(m0$cens$none))
yes("no external censoring: weights in (0, 1] and finite HRs", all(m0$a0 > 0 & m0$a0 <= 1) && all(is.finite(m0$fits$HR)))

finish(list(box_p = bp_info))
