# B8 runs/1: the Bayesian-linear-model MEM of borrowr::pate() against an independent closed form.
#   cd codebase/methods/B8_mem_bart/runs/1 && Rscript run.R        (about 30 s)
# Data: data(adapt) shipped with borrowr (Primary 61, Supp1 55, Supp2 64 rows; both arms in every source), the formula of
# ?pate: y ~ treatment * x + treatment * I(x^2). Three prior settings for exchangeability.
# Reference, written here from the normal-inverse-gamma model (not from the package's dmvt route): per data set (a
# source alone, or the primary pooled with its exchangeable sources) the prior is beta | s2 ~ N(mu0, s2 V0),
# s2 ~ IG(a, b) with the package's choices mu0 = (mean y, 0, ...), V0 = n (X'X)^-1, and IG mean s2_hat (the OLS
# residual variance) and SD sqrt(2) s2_hat^2, i.e. b = s2_hat + 1 / (2 s2_hat), a = 2 + 1 / (2 s2_hat^2). Log marginal likelihood from the NIG normalising constants; posterior mean mu* and
# Var(beta | y) = b* / (a* - 1) V*; MEM log likelihood = pooled primary fit + the separate fits of the non-exchangeable
# sources; MEM posterior probability = prior x likelihood, normalised; PATE posterior mean of a MEM =
# mean over primary rows of (x1 - x0)' mu* (the Bayesian-bootstrap weights average to 1/n).
# Tolerances: log marginal likelihoods 1e-6 (about 440 in size; the package goes through a 180 x 180 t density),
# MEM probabilities 1e-7 (what 1e-6 on the log likelihoods allows); posterior means of
# beta and of the PATE: |z| <= 4 with the Monte Carlo SE of 20,000 independent draws; posterior variances of beta:
# within 5% (relative).
source(file.path("..", "common.R"))
data(adapt)
form <- y ~ treatment * x + treatment * I(x^2)
nd <- 20000
logdet <- function(M) as.numeric(determinant(M, logarithm = TRUE)$modulus)
nig <- function(Y, X) {
  n <- nrow(X); XtX <- crossprod(X); V0inv <- XtX / n; V0 <- solve(V0inv)
  mu0 <- c(mean(Y), rep(0, ncol(X) - 1))
  s2 <- sum(qr.resid(qr(X), Y)^2) / (n - qr(X)$rank); b <- s2 + 1 / (2 * s2); a <- 2 + 1 / (2 * s2^2)
  P <- V0inv + XtX; Vs <- solve(P); ms <- drop(Vs %*% (V0inv %*% mu0 + crossprod(X, Y)))
  as <- a + n / 2; bs <- b + 0.5 * drop(t(mu0) %*% V0inv %*% mu0 + sum(Y^2) - t(ms) %*% P %*% ms)
  list(logml = -n / 2 * log(2 * pi) + 0.5 * (logdet(Vs) - logdet(V0)) + a * log(b) - as * log(bs) + lgamma(as) - lgamma(a),
       mean = ms, var = diag(bs / (as - 1) * Vs))
}
src <- factor(adapt$source, levels = c("Primary", "Supp1", "Supp2"))
X <- model.matrix(form, adapt); Y <- adapt$y
prim <- adapt[src == "Primary", ]
X0 <- model.matrix(form, transform(prim, treatment = 0)); X1 <- model.matrix(form, transform(prim, treatment = 1))
dx <- colMeans(X1 - X0)
results <- list()
for (ep in list(c(0.5, 0.5), c(0.2, 0.8), c(0.9, 0.1))) {
  tag <- sprintf("exch_prob (%s)", paste(ep, collapse = ", "))
  set.seed(20261128)
  est <- pate(form, data = adapt, estimator = "bayesian_lm", src_var = "source", primary_source = "Primary",
              trt_var = "treatment", exch_prob = ep, ndpost = nd)
  mems <- est$MEMs
  sep <- lapply(levels(src), function(s) nig(Y[src == s], X[src == s, , drop = FALSE]))
  ref_ll <- ref_prior <- ref_pate <- numeric(ncol(mems)); ref_beta <- ref_var <- matrix(NA, ncol(X), ncol(mems))
  for (k in seq_len(ncol(mems))) {
    ex <- mems[-1, k]; inpool <- src %in% c("Primary", rownames(mems)[-1][ex])
    pool <- nig(Y[inpool], X[inpool, , drop = FALSE])
    ref_ll[k] <- pool$logml + sum(vapply(which(!ex), function(j) sep[[j + 1]]$logml, 0))
    ref_prior[k] <- prod(ifelse(ex, ep, 1 - ep))
    ref_beta[, k] <- pool$mean; ref_var[, k] <- pool$var; ref_pate[k] <- sum(dx * pool$mean)
  }
  ref_pp <- ref_prior * exp(ref_ll - max(ref_ll)); ref_pp <- ref_pp / sum(ref_pp)
  cmp(paste(tag, "log marginal likelihood of each MEM"), est$log_marg_like, ref_ll, 1e-6)
  cmp(paste(tag, "MEM posterior probabilities"), est$post_probs, ref_pp, 1e-7)
  zcmp(paste(tag, "posterior means of beta, every MEM"), est$beta_post_mean, ref_beta, sqrt(ref_var / nd))
  cmp(paste(tag, "posterior variances of beta / closed form, every MEM (relative)"), est$beta_post_var / ref_var, 1, 0.05)
  mp <- est$mem_pate_post
  zcmp(paste(tag, "PATE posterior mean of each MEM"), colMeans(mp), ref_pate, apply(mp, 2, sd) / sqrt(nd))
  zcmp(paste(tag, "PATE posterior mean (MEM mixture)"), mean(est$pate_post), sum(ref_pp * ref_pate), sd(est$pate_post) / sqrt(nd))
  results[[tag]] <- list(mem_exchangeable = apply(1 * mems[-1, ], 2, paste, collapse = ""), post_probs = unname(est$post_probs),
                         pate_mean = mean(est$pate_post), pate_sd = sd(est$pate_post), mem_pate_mean_closed_form = ref_pate)
}
finish(list(results = results))
