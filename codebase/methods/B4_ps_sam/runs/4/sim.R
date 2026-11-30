# B4 runs/4: the simulation study of Zhao, Yang, Laird, Chen & Yuan (2025), J Biopharm Stat 35(6), section 3.
# One replicate = one current trial (n_t treated, n_c controls) and one historical control set (n_h), analysed by
# eight methods: No-borrow, SAM prior, PS matching, PS-SAM_M, IPTW, PS-SAM_W, PS-CP_M, PS-CP_W.
# Every setting follows section 3.1 of the paper; where the paper does not fix a setting, the choice is in SETTINGS
# below and in params.json.
suppressPackageStartupMessages({ library(RBesT); library(MatchIt); library(SAMprior) })

SETTINGS <- list(
  n_t = 200, n_c = 100, n_h = 300,
  p_x1 = 0.5, mu_x2 = 0, mu_x3 = 0.5,                                   # equation (4)
  binary = list(beta = c(-1.4, -0.5, 1, 2), lambda_alt = 0.9, delta = 0.15),
  normal = list(beta = c(0, 1.8, 0.9, -2), lambda_alt = 1, sd = 3.5, delta = 1),
  hist_x = list(S1 = c(0.8, -0.4, -0.2), S2 = c(0.3, 0.4, 1.1), S3 = c(0.6, -0.5, 1), S4 = c(0.7, 0.2, -0.1)),
  match_ratio = 2, caliper = 0.2,                                        # 2:1 nearest neighbour, 0.2 SD of the logit PS
  trim = c(0.1, 0.9),                                                    # IPTW trimming (the paper's example; SAMprior's default)
  cp_ig = c(0.01, 0.01)                                                  # InverseGamma(0.01, 0.01) for PS-CP (two readings, below)
)
SCENARIOS <- list(
  S1 = list(endpoint = "binary", hist = "S1", alt = FALSE), S2 = list(endpoint = "binary", hist = "S2", alt = TRUE),
  S3 = list(endpoint = "normal", hist = "S3", alt = FALSE), S4 = list(endpoint = "normal", hist = "S4", alt = TRUE))
METHODS <- c("No-borrow", "SAM prior", "PS Matching", "PS-SAM_M", "IPTW", "PS-SAM_W", "PS-CP_M", "PS-CP_W")
# PS-CP is run under two readings of its tau prior; their rows are "PS-CP_M [printed]", "PS-CP_M [variance_ig]", ...

# ---------------------------------------------------------------- data
gen_x <- function(n, p1, m2, m3) cbind(X1 = rbinom(n, 1, p1), X2 = rnorm(n, m2), X3 = rnorm(n, m3))
gen_y <- function(X, trt, endpoint, lambda) {
  if (endpoint == "binary") {
    b <- SETTINGS$binary$beta
    rbinom(nrow(X), 1, plogis(b[1] + X %*% b[2:4] + lambda * trt))
  } else {
    b <- SETTINGS$normal$beta
    as.numeric(X %*% b[2:4] + lambda * trt + rnorm(nrow(X), 0, SETTINGS$normal$sd))
  }
}
# phi = share of historical controls whose covariates come from the shifted distribution ((1 - phi) n_h from (4))
gen_data <- function(endpoint, hist, phi, lambda) {
  S <- SETTINGS; n_shift <- round(phi * S$n_h)
  Xt <- gen_x(S$n_t, S$p_x1, S$mu_x2, S$mu_x3); Xc <- gen_x(S$n_c, S$p_x1, S$mu_x2, S$mu_x3)
  hx <- S$hist_x[[hist]]
  Xh <- rbind(gen_x(S$n_h - n_shift, S$p_x1, S$mu_x2, S$mu_x3), gen_x(n_shift, hx[1], hx[2], hx[3]))
  list(yt = gen_y(Xt, 1, endpoint, lambda), yc = gen_y(Xc, 0, endpoint, 0), yh = gen_y(Xh, 0, endpoint, 0),
       Xc = Xc, Xh = Xh)
}

# ---------------------------------------------------------------- PS step
# PS = P(current control | x), logistic regression on current + historical controls. covs = the covariates in the PS
# model (X3 left out = "with unmeasured confounder").
ps_fit <- function(d, covs) {
  df <- data.frame(G = rep(1:0, c(nrow(d$Xc), nrow(d$Xh))), rbind(d$Xc, d$Xh)[, covs, drop = FALSE])
  list(df = df, f = stats::as.formula(paste("G ~", paste(covs, collapse = " + "))))
}
# matched historical controls: MatchIt nearest neighbour, ratio 2 (two historical per current control), caliper 0.2 SD
# of the logit PS, without replacement
ps_match <- function(d, covs) {
  p <- ps_fit(d, covs)
  m <- MatchIt::matchit(p$f, data = p$df, method = "nearest", distance = "glm", link = "linear.logit",
                        ratio = SETTINGS$match_ratio, caliper = SETTINGS$caliper)
  idx <- which(m$weights > 0 & p$df$G == 0) - nrow(d$Xc)
  list(y = d$yh[idx], n = length(idx))
}
# IPTW (ATT odds weights e / (1 - e)) of the historical controls whose PS lies in the trimming range, rescaled to Kish's
# n* = (sum w)^2 / sum w^2 (section 2.2.2)
ps_weight <- function(d, covs) {
  p <- ps_fit(d, covs)
  e <- stats::glm(p$f, data = p$df, family = stats::binomial())$fitted.values
  eh <- e[p$df$G == 0]; keep <- eh >= SETTINGS$trim[1] & eh <= SETTINGS$trim[2]
  w <- eh[keep] / (1 - eh[keep]); nstar <- sum(w)^2 / sum(w^2)
  list(y = d$yh[keep], w = w / sum(w) * nstar, nstar = nstar, kept = sum(keep))
}

# ---------------------------------------------------------------- priors (section 2)
# informative component pi1 from (possibly weighted) historical controls
pi1_binary <- function(y, w = rep(1, length(y))) { s <- sum(w * y); mixbeta(inf = c(1, 1 + s, 1 + sum(w) - s)) }
pi1_normal <- function(y, w = rep(1, length(y))) {
  n <- sum(w); m <- sum(w * y) / n; s2 <- sum(w * (y - m)^2) / (n - 1)
  mixnorm(inf = c(1, m, sqrt(s2 / n)), sigma = sqrt(s2))
}
# vague component pi0: Beta(1, 1); normal: SAMprior's default unit-information prior N(mean of pi1, sigma of pi1)
pi0 <- function(p1) {
  if (inherits(p1, "betaMix")) mixbeta(vague = c(1, 1, 1))
  else mixnorm(vague = c(1, summary(p1)["mean"], RBesT::sigma(p1)), sigma = RBesT::sigma(p1))
}
# SAM weight: LRT at the clinically significant difference delta, theta_h = posterior mean of pi1 (SAMprior::SAM_weight)
sam_w <- function(p1, yc, delta) {
  if (inherits(p1, "betaMix")) SAM_weight(p1, data = yc, delta = delta, method.w = "LRT")
  else SAM_weight(p1, data = yc, delta = delta, method.w = "LRT", sigma = sd(yc))
}

# ---------------------------------------------------------------- PS-CP (commensurate prior, section 3.1)
# theta_c | theta_h, V ~ N(theta_h, V) on the logit scale (binary) or the mean scale (normal), V = 1/tau; theta_h ~ pi1
# (binary: the logit of the Beta, by its exact mean and variance). The paper prints "log(tau) ~ InverseGamma(0.01,
# 0.01)". Two readings are run: "printed" = log(tau) ~ IG(0.01, 0.01) as written (so tau > 1); "variance_ig" = the
# variance V = 1/tau ~ IG(0.01, 0.01), i.e. tau ~ Gamma(0.01, 0.01), the usual vague prior. V is integrated on a grid
# of log V (step 0.05, |log V| <= 25); the prior mass below the grid goes to V = 0 (full pooling) and above it to
# V = 1e11 (no pooling).
cp_points <- function(prior, a = SETTINGS$cp_ig[1], b = SETTINGS$cp_ig[2]) {
  edges <- seq(-25, 25, by = 0.05); v <- exp(edges)
  FV <- switch(prior,     # P(V <= v)
    printed = ifelse(v < 1, pgamma(1 / (-log(pmin(v, 1 - 1e-16))), a, rate = b, lower.tail = TRUE), 1),
    variance_ig = pgamma(1 / v, a, rate = b, lower.tail = FALSE))
  ev <- c(0, exp((edges[-1] + edges[-length(edges)]) / 2), 1e11); wt <- c(FV[1], diff(FV), 1 - FV[length(FV)])
  keep <- wt > 1e-14; list(ev = ev[keep], wt = wt[keep] / sum(wt[keep]))
}
CP_PRIORS <- c("printed", "variance_ig")
CP_POINTS <- setNames(lapply(CP_PRIORS, cp_points), CP_PRIORS)
THETA_GRID <- local({ x <- seq(-12, 12, length.out = 6001); list(eta = x, theta = plogis(x)) })
# Speed-ups that change nothing beyond relative 1e-6: V points far below v act as V = 0; far above v + se^2 the
# N(m, v + V) density is flat where the likelihood lives (binary) or the posterior is the current data alone (normal);
# those points are merged after their own weights are taken into account.
cp_binary <- function(p1, yc, pts) {
  a <- p1[2, 1]; b <- p1[3, 1]; m <- digamma(a) - digamma(b); v <- trigamma(a) + trigamma(b)
  ll <- dbinom(sum(yc), length(yc), THETA_GRID$theta, log = TRUE)
  win <- which(ll > max(ll) - 40); win <- seq(max(1, min(win) - 1), min(length(ll), max(win) + 1))  # where the likelihood lives
  eta <- THETA_GRID$eta[win]; span <- max(abs(eta - m))^2
  lo <- pts$ev < 1e-6 * v; hi <- pts$ev > 1e6 * (v + span); mid <- !lo & !hi
  ev <- c(if (any(lo)) 0, pts$ev[mid]); wt <- c(if (any(lo)) sum(pts$wt[lo]), pts$wt[mid])
  lp <- outer(eta, ev, function(e, V) dnorm(e, m, sqrt(v + V), log = TRUE)) + rep(log(wt), each = length(eta))
  if (any(hi)) lp <- cbind(lp, log(sum(pts$wt[hi] / sqrt(2 * pi * (v + pts$ev[hi])))))   # flat part of the prior
  mx <- apply(lp, 1, max); lprior <- mx + log(rowSums(exp(lp - mx)))
  lpost <- lprior + ll[win]; post <- exp(lpost - max(lpost)); post <- post / sum(post)
  list(kind = "grid", eta = eta, mass = post)
}
cp_normal <- function(p1, yc, pts) {
  m <- p1[2, 1]; v <- p1[3, 1]^2; s <- sd(yc); se2 <- s^2 / length(yc); yb <- mean(yc)
  pv <- v + pts$ev; lw <- log(pts$wt) + dnorm(yb, m, sqrt(pv + se2), log = TRUE)
  w <- exp(lw - max(lw)); w <- w / sum(w)
  postv <- 1 / (1 / pv + 1 / se2); postm <- postv * (m / pv + yb / se2)
  lo <- pts$ev < 1e-6 * v; hi <- pts$ev > 1e6 * (v + se2); mid <- !lo & !hi
  W <- c(sum(w[lo]), w[mid], sum(w[hi])); M <- c(m * se2 / (v + se2) + yb * v / (v + se2), postm[mid], yb)
  V <- c(v * se2 / (v + se2), postv[mid], se2); k <- W > 1e-12; W <- W[k] / sum(W[k])
  do.call(mixnorm, c(lapply(seq_along(W), function(j) c(W[j], M[k][j], sqrt(V[k][j]))), list(sigma = s)))
}

# ---------------------------------------------------------------- posterior summaries
# ELIR effective sample size (Neuenschwander et al. 2020) of a posterior given as mass on the logit grid: the posterior
# mean of i_post(theta) / i_F(theta), i_F = 1 / (theta (1 - theta)), computed on the theta scale
elir_grid <- function(g) {
  th <- plogis(g$eta); h <- diff(g$eta)[1]
  lf <- log(pmax(g$mass, 1e-300)) - log(h) - log(th * (1 - th))      # log density on the theta scale
  g1 <- diff(lf) / diff(th); tm <- (th[-1] + th[-length(th)]) / 2       # first derivative at the midpoints
  g2 <- diff(g1) / diff(tm); tc <- th[2:(length(th) - 1)]               # second derivative at the inner points
  ms <- g$mass[2:(length(th) - 1)]; ok <- ms > 1e-12
  sum(ms[ok] * (-g2[ok]) * tc[ok] * (1 - tc[ok])) / sum(ms[ok])
}
# P(theta_t > theta_c), posterior means, ESS of the control posterior (normal: in units of the current-control sd)
summ_binary <- function(post_c, yt, sigma_ref = NULL) {
  at <- 1 + sum(yt); bt <- 1 + length(yt) - sum(yt)
  if (is.list(post_c) && identical(post_c$kind, "grid")) {
    th <- plogis(post_c$eta)
    p <- sum(post_c$mass * pbeta(th, at, bt, lower.tail = FALSE)); mc <- sum(post_c$mass * th); ess <- elir_grid(post_c)
  } else {
    p <- sum(vapply(seq_len(ncol(post_c)), function(k) post_c[1, k] * stats::integrate(function(x)
      dbeta(x, post_c[2, k], post_c[3, k]) * pbeta(x, at, bt, lower.tail = FALSE), 0, 1, rel.tol = 1e-8)$value, 0))
    mc <- summary(post_c)["mean"]; ess <- RBesT::ess(post_c, method = "elir")
  }
  c(stat = unname(p), diff = unname(at / (at + bt) - mc), ess = unname(ess))
}
# ELIR ESS of a normal mixture with many components (PS-CP normal posteriors, several hundred components) on a grid:
# the posterior mean of -(log f)'' times sigma^2. RBesT::ess is used for mixtures of up to 3 components.
elir_normal_grid <- function(post_c, sigma_ref) {
  w <- post_c[1, ]; m <- post_c[2, ]; s <- post_c[3, ]
  mu <- sum(w * m); sdm <- sqrt(sum(w * (s^2 + m^2)) - mu^2)
  k <- w > 1e-9 * max(w); w <- w[k]; m <- m[k]; s <- s[k]
  tg <- seq(mu - 12 * sdm, mu + 12 * sdm, length.out = 2001); h <- tg[2] - tg[1]
  z <- sweep(outer(tg, m, "-"), 2, s, "/")
  f <- as.numeric(exp(-0.5 * z^2) %*% (w / s)) / sqrt(2 * pi)
  lf <- log(pmax(f, 1e-300)); d2 <- (lf[-(1:2)] - 2 * lf[2:(length(lf) - 1)] + lf[1:(length(lf) - 2)]) / h^2
  fi <- f[2:(length(f) - 1)]
  sum(fi * (-d2)) / sum(fi) * sigma_ref^2
}
summ_normal <- function(post_c, yt, sigma_ref) {
  mt <- mean(yt); vt <- var(yt) / length(yt)        # treatment arm: flat prior, N(ybar_t, s_t^2 / n_t)
  p <- sum(post_c[1, ] * pnorm((mt - post_c[2, ]) / sqrt(vt + post_c[3, ]^2)))
  ess <- if (ncol(post_c) <= 3) RBesT::ess(post_c, method = "elir", sigma = sigma_ref) else elir_normal_grid(post_c, sigma_ref)
  c(stat = p, diff = unname(mt - sum(post_c[1, ] * post_c[2, ])), ess = unname(ess))
}

# ---------------------------------------------------------------- one replicate
# returns a data.frame: one row per (method, PS model) with stat = P(theta_t > theta_c), diff = posterior mean of
# theta_t - theta_c, ess = ELIR ESS of the control posterior, w_prior / w_post = SAM weight before / after the update,
# n_hist = historical controls used (matched count or Kish n*)
# part = "main": every method except PS-CP; "cp": PS-CP only (both readings); the data depend only on the seed
one_rep <- function(endpoint, hist, phi, lambda, ps_models = list(noU = c("X1", "X2", "X3"), U = c("X1", "X2")), part = "main") {
  only_cp <- part == "cp"
  d <- gen_data(endpoint, hist, phi, lambda)
  bin <- endpoint == "binary"; delta <- if (bin) SETTINGS$binary$delta else SETTINGS$normal$delta
  P1 <- if (bin) pi1_binary else pi1_normal
  summ <- if (bin) summ_binary else summ_normal
  upd <- function(prior) if (bin) postmix(prior, n = length(d$yc), r = sum(d$yc)) else
    postmix(prior, m = mean(d$yc), se = sd(d$yc) / sqrt(length(d$yc)))
  rows <- list()
  add <- function(method, model, post, w = NA, n_hist = NA) {
    s <- summ(post, d$yt, sd(d$yc))
    wp <- if (is.na(w)) NA else post[1, 1]
    rows[[length(rows) + 1]] <<- data.frame(method = method, ps_model = model, stat = s[["stat"]], diff = s[["diff"]],
                                            ess = s[["ess"]], w_prior = w, w_post = unname(wp), n_hist = n_hist)
  }
  sam_post <- function(p1) {
    w <- sam_w(p1, d$yc, delta)
    prior <- if (bin) SAM_prior(p1, pi0(p1), weight = w) else SAM_prior(p1, pi0(p1), weight = w, sigma = RBesT::sigma(p1))
    list(post = upd(prior), w = w)
  }
  cp <- function(p1, tag, model, n_hist) for (pr in CP_PRIORS)
    add(paste0(tag, " [", pr, "]"), model, if (bin) cp_binary(p1, d$yc, CP_POINTS[[pr]]) else cp_normal(p1, d$yc, CP_POINTS[[pr]]), NA, n_hist)
  p1_all <- P1(d$yh)
  if (!only_cp) {
    add("No-borrow", "none", upd(pi0(p1_all)))
    s <- sam_post(p1_all); add("SAM prior", "none", s$post, s$w, length(d$yh))
  }
  for (mn in names(ps_models)) {
    covs <- ps_models[[mn]]
    mt <- ps_match(d, covs); p1m <- P1(mt$y); wt <- ps_weight(d, covs); p1w <- P1(wt$y, wt$w)
    if (!only_cp) {
      add("PS Matching", mn, upd(p1m), 1, mt$n)
      s <- sam_post(p1m); add("PS-SAM_M", mn, s$post, s$w, mt$n)
      add("IPTW", mn, upd(p1w), 1, wt$nstar)
      s <- sam_post(p1w); add("PS-SAM_W", mn, s$post, s$w, wt$nstar)
    }
    if (only_cp) { cp(p1m, "PS-CP_M", mn, mt$n); cp(p1w, "PS-CP_W", mn, wt$nstar) }
  }
  if (only_cp) return(do.call(rbind, rows))
  # No-borrow with only the first 100 treated patients (check of the arm sizes behind the paper's No-borrow MSE)
  nb100 <- summ(upd(pi0(p1_all)), d$yt[1:100], sd(d$yc))
  rows[[length(rows) + 1]] <- data.frame(method = "No-borrow (n_t = 100)", ps_model = "none", stat = nb100[["stat"]],
                                         diff = nb100[["diff"]], ess = nb100[["ess"]], w_prior = NA, w_post = NA, n_hist = NA)
  do.call(rbind, rows)
}

# true theta_t - theta_c in the current population (binary: by numerical integration over X; normal: lambda)
true_diff <- function(endpoint, lambda) {
  if (endpoint == "normal" || lambda == 0) return(lambda)
  b <- SETTINGS$binary$beta; S <- SETTINGS
  f <- function(lam) sum(vapply(0:1, function(x1) dbinom(x1, 1, S$p_x1) * stats::integrate(function(x2)
    vapply(x2, function(z2) stats::integrate(function(x3) plogis(b[1] + b[2] * x1 + b[3] * z2 + b[4] * x3 + lam) *
      dnorm(x3, S$mu_x3), -Inf, Inf, rel.tol = 1e-10)$value, 0) * dnorm(x2, S$mu_x2), -Inf, Inf, rel.tol = 1e-10)$value, 0))
  f(lambda) - f(0)
}
