# B1 runs/2: beastt's IPW power prior and robust mixture posterior (binary and normal) against closed forms written here.
#   cd codebase/methods/B1_ps_pp/runs/2 && Rscript run.R      (a few seconds)
# Data: examples/datasets synthetic_pscl_imbalanced_v1, _balanced_v1, _imbalanced_drift_neg_v1 (binary) and
# synthetic_pscl_continuous_imbalanced_v1 (normal); internal = current controls, external = external controls.
# beastt: calc_prop_scr(~ x1 + x2 + x3 + x4) -> calc_power_prior_beta / _norm -> robust mixture 0.5 / 0.5 -> calc_post_beta /
# _norm. Settings as in the package vignettes: binary initial and vague prior Beta(0.5, 0.5); normal initial prior
# N(0, 100), external and internal SDs known (the sample SDs), vague component variance x n_external (robustify_norm).
# Ours: e from glm(binomial) of internal vs external on x1-x4, weight e / (1 - e) for external patients;
#  - binary power prior Beta(a0 + sum w y, b0 + sum w (1 - y)); posterior component k Beta(a_k + x, b_k + n - x) with weight
#    ∝ pi_k B(a_k + x, b_k + n - x) / B(a_k, b_k);
#  - normal power prior N(m, s^2), 1/s^2 = sum w / sd0^2 + 1/100^2, m = s^2 (sum w y / sd0^2 + 0 / 100^2); posterior component
#    k normal with precision n / sd1^2 + 1/s_k^2 and weight ∝ pi_k N(ybar | m_k, s_k^2 + sd1^2 / n).
# beastt fits the PS with glm's default convergence (relative change 1e-8); ours is converged to 1e-14, so the weights
# agree to about 1e-9 and what is summed over 300 of them to about 1e-8: tolerance 1e-8 for the weights, 1e-7 for what
# is built on them (1e-10 for the binary posterior mean and SD, which move far less).
source("../common.R"); suppressPackageStartupMessages({ library(beastt); library(distributional) })
ipw <- function(ic, ec) {
  all <- rbind(transform(ic, g = 1), transform(ec, g = 0))
  e <- glm(g ~ x1 + x2 + x3 + x4, family = binomial(), data = all, control = glm.control(epsilon = 1e-14, maxit = 100))$fitted.values
  (e / (1 - e))[all$g == 0]
}
mixstat <- function(w, m, v) { mu <- sum(w * m); c(mean = mu, sd = sqrt(sum(w * (v + m^2)) - mu^2)) }
info <- list()
for (ds in c("synthetic_pscl_imbalanced_v1", "synthetic_pscl_balanced_v1", "synthetic_pscl_imbalanced_drift_neg_v1")) {
  d <- read_ds(ds); ic <- d[d$grp == 1 & d$arm == "control", ]; it <- d[d$grp == 1 & d$arm == "treatment", ]; ec <- d[d$grp == 0, ]
  pso <- calc_prop_scr(internal_df = ic, external_df = ec, id_col = id, model = ~ x1 + x2 + x3 + x4)
  w <- ipw(ic, ec)
  pp <- calc_power_prior_beta(pso, response = outcome, prior = dist_beta(0.5, 0.5)); pa <- parameters(pp)
  ab <- c(0.5 + sum(w * ec$outcome), 0.5 + sum(w * (1 - ec$outcome)))
  mix <- dist_mixture(informative = pp, vague = dist_beta(0.5, 0.5), weights = c(0.5, 0.5))
  post <- calc_post_beta(ic, response = outcome, prior = mix); postt <- calc_post_beta(it, response = outcome, prior = dist_beta(0.5, 0.5))
  x <- sum(ic$outcome); n <- nrow(ic); a <- c(ab[1], 0.5); b <- c(ab[2], 0.5)
  lw <- log(0.5) + lbeta(a + x, b + n - x) - lbeta(a, b); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  A1 <- a + x; B1 <- b + n - x; ms <- mixstat(pw, A1 / (A1 + B1), A1 * B1 / ((A1 + B1)^2 * (A1 + B1 + 1)))
  pp_post <- parameters(post); comp <- t(sapply(pp_post$dist[[1]], function(z) unlist(parameters(z))))
  lab <- paste0("binary ", sub("synthetic_pscl_", "", ds))
  cmp(paste0(lab, ": IPW weights = e / (1 - e)"), pso$external_df$`___weight___`, w, 1e-8)
  cmp(paste0(lab, ": power prior Beta parameters"), c(pa$shape1, pa$shape2), ab, 1e-7)
  cmp(paste0(lab, ": posterior components and weights"), c(comp[, 1], comp[, 2], pp_post$w[[1]]), c(A1, B1, pw), 1e-7)
  cmp(paste0(lab, ": posterior mean and SD"), c(mean(post), sqrt(variance(post))), ms, 1e-10)
  cmp(paste0(lab, ": treated arm, Beta(0.5, 0.5) prior"), c(mean(postt)), (0.5 + sum(it$outcome)) / (1 + nrow(it)), 1e-12)
  info[[lab]] <- list(sum_ipw = sum(w), posterior_weight_informative = pw[1], control_mean = ms[["mean"]])
}
d <- read_ds("synthetic_pscl_continuous_imbalanced_v1"); ic <- d[d$grp == 1 & d$arm == "control", ]; ec <- d[d$grp == 0, ]
pso <- calc_prop_scr(internal_df = ic, external_df = ec, id_col = id, model = ~ x1 + x2 + x3 + x4); w <- ipw(ic, ec)
sd0 <- sd(ec$outcome); sd1 <- sd(ic$outcome); n0 <- nrow(ec); n <- nrow(ic)
pp <- calc_power_prior_norm(pso, response = outcome, prior = dist_normal(0, 100), external_sd = sd0); pa <- parameters(pp)
s2 <- 1 / (sum(w) / sd0^2 + 1 / 100^2); m <- s2 * (sum(w * ec$outcome) / sd0^2)
mix <- robustify_norm(pp, n0, weights = c(0.5, 0.5))
post <- calc_post_norm(ic, response = outcome, prior = mix, internal_sd = sd1)
mk <- c(m, m); vk <- c(s2, s2 * n0); yb <- mean(ic$outcome)
lw <- log(0.5) + dnorm(yb, mk, sqrt(vk + sd1^2 / n), log = TRUE); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
P <- n / sd1^2 + 1 / vk; pm <- (n * yb / sd1^2 + mk / vk) / P; ms <- mixstat(pw, pm, 1 / P)
pp_post <- parameters(post); comp <- t(sapply(pp_post$dist[[1]], function(z) unlist(parameters(z))))
cmp("normal continuous_imbalanced_v1: IPW weights = e / (1 - e)", pso$external_df$`___weight___`, w, 1e-8)
cmp("normal continuous_imbalanced_v1: power prior mean and SD", c(pa$mu, pa$sigma), c(m, sqrt(s2)), 1e-7)
cmp("normal continuous_imbalanced_v1: vague component N(m, n_ext s^2)", c(mix_means(mix), mix_sigmas(mix)), c(mk, sqrt(vk)), 1e-7)
cmp("normal continuous_imbalanced_v1: posterior components and weights", c(comp[, 1], comp[, 2], pp_post$w[[1]]), c(pm, 1 / sqrt(P), pw), 1e-7)
cmp("normal continuous_imbalanced_v1: posterior mean and SD", c(mean(post), sqrt(variance(post))), ms, 1e-7)
info[["normal continuous_imbalanced_v1"]] <- list(sum_ipw = sum(w), posterior_weight_informative = pw[1], control_mean = ms[["mean"]])
finish(list(data_sets = info))
