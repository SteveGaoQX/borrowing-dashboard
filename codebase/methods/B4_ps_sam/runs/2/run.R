# B4 runs/2: the SAM step. Weight, prior and posterior against the closed-form likelihood-ratio test and the official
# package calls.   cd codebase/methods/B4_ps_sam/runs/2 && Rscript run.R      (about 10 s)
# Binary (synthetic_pscl_imbalanced_v1, delta 0.05 / 0.1 / 0.2): w = 1 / (1 + R) with
# R = max(Bin(x | n, theta_h + delta), Bin(x | n, theta_h - delta)) / Bin(x | n, theta_h) (SAMprior clips at 0.01 / 0.99),
# theta_h = mean of the PS prior; = SAMprior::SAM_weight; the mixture = SAMprior::SAM_prior; the posterior mean / SD and
# posterior informative weight = RBesT::postmix. Prior odds 0.25: SAMprior's PPR weight 1 / (1 + R / 0.25).
# Continuous (synthetic_pscl_continuous_imbalanced_v1, default delta = 0.2 x current-control SD): the PS prior =
# SAMprior::PS_prior.norm, w = SAM_weight = the closed-form normal R, mixture = SAM_prior, posterior = postmix, ELIR ESS =
# RBesT::ess. Tolerance 1e-12 (weights) / 1e-10 (priors, posteriors) / 1e-8 (ESS).
source(file.path("..", "common.R"))
ds <- load_ds("synthetic_pscl_imbalanced_v1"); ref <- recompute_ps_prior(ds)
yc <- ref$yc; n <- length(yc); x <- sum(yc); th <- ref$beta[1] / sum(ref$beta)
if_prior <- RBesT::mixbeta(c(1, ref$beta[1], ref$beta[2]))
for (delta in c(0.05, 0.1, 0.2)) {
  r <- run_configuration(env(list(delta = delta)), ds); tag <- sprintf("binary delta %g", delta)
  R <- max(dbinom(x, n, min(th + delta, 0.99)), dbinom(x, n, max(th - delta, 0.01))) / dbinom(x, n, th)
  cmp(paste(tag, "weight vs closed-form 1/(1+R)"), r$borrowing$weight$value, 1 / (1 + R), 1e-12)
  cmp(paste(tag, "theta_h"), r$borrowing$conflict_diagnostics$theta_h, th, 1e-12)
  w_pkg <- unname(suppressMessages(SAMprior::SAM_weight(if.prior = if_prior, delta = delta, data = yc)))
  cmp(paste(tag, "weight vs SAMprior::SAM_weight"), r$borrowing$weight$value, w_pkg, 1e-12)
  prior_pkg <- suppressMessages(SAMprior::SAM_prior(if.prior = if_prior, nf.prior = RBesT::mixbeta(c(1, 1, 1)), weight = w_pkg))
  cmp(paste(tag, "mixture vs SAMprior::SAM_prior"), beta_matrix(r$borrowing$control_prior_mixture), prior_pkg[1:3, ], 1e-10)
  post <- RBesT::postmix(prior_pkg, r = x, n = n)
  cmp(paste(tag, "posterior mean, sd, informative weight vs RBesT::postmix"),
      c(r$estimates$p_control$mean, r$estimates$p_control$sd, r$borrowing$conflict_diagnostics$posterior_informative_weight),
      c(summary(post)["mean"], summary(post)["sd"], post[1, 1]), 1e-10)
}
q <- run_configuration(env(list(delta = 0.1, prior_odds = 0.25)), ds)
R <- q$borrowing$conflict_diagnostics$likelihood_ratio_R
w_ppr <- unname(suppressMessages(SAMprior::SAM_weight(if.prior = if_prior, theta.h = th, method.w = "PPR", prior.odds = 0.25, delta = 0.1, data = yc)))
cmp("binary prior odds 0.25: weight vs SAM_weight(PPR)", q$borrowing$weight$value, w_ppr, 1e-12)
cmp("binary prior odds 0.25: weight vs 1/(1+R/0.25)", q$borrowing$weight$value, 1 / (1 + R / 0.25), 1e-12)
# continuous
dc <- load_ds("synthetic_pscl_continuous_imbalanced_v1"); rc <- recompute_ps_prior(dc)
dat <- data.frame(G = rc$G, A = 0, Y = rc$ctl$outcome, rc$ctl[c("x1", "x2", "x3", "x4")])
hp <- suppressMessages(SAMprior::PS_prior.norm(formula = "G ~ x1 + x2 + x3 + x4", data = dat, distance = "glm", ps.method = "Weighting",
                                               outcome = "Y", study = "G", treat = "A", trim = c(0.1, 0.9)))
cmp("continuous PS prior: PS_prior.norm vs recomputation", c(hp[2:3, 1], RBesT::sigma(hp)), c(rc$normal, rc$sigma), 1e-10)
yc2 <- rc$yc; s0 <- 100 * dc$current$control$sd
r <- run_configuration(env(list(), normal_estimand(0, s0)), dc); cd <- r$borrowing$conflict_diagnostics
delta <- 0.2 * sd(yc2)
cmp("continuous default delta = 0.2 x current-control sd", cd$delta, delta, 1e-12)
w <- unname(suppressMessages(SAMprior::SAM_weight(if.prior = hp, delta = delta, data = yc2)))
m <- mean(yc2); nn <- length(yc2); s <- sd(yc2); thn <- rc$normal[1]
Rn <- exp(max(-nn * delta * (delta - 2 * m + 2 * thn) / (2 * s^2), -nn * delta * (delta + 2 * m - 2 * thn) / (2 * s^2)))
cmp("continuous weight vs SAMprior::SAM_weight", r$borrowing$weight$value, w, 1e-10)
cmp("continuous weight vs closed-form 1/(1+R)", r$borrowing$weight$value, 1 / (1 + Rn), 1e-10)
sp <- suppressMessages(SAMprior::SAM_prior(if.prior = hp, nf.prior = RBesT::mixnorm(c(1, 0, s0)), weight = w))
cmp("continuous mixture vs SAM_prior", normal_matrix(r$borrowing$control_prior_mixture), sp[1:3, ], 1e-10)
post <- RBesT::postmix(sp, data = yc2)
cmp("continuous posterior mean, sd vs postmix", c(r$estimates$mean_control$mean, r$estimates$mean_control$sd), c(summary(post)["mean"], summary(post)["sd"]), 1e-10)
ess <- setNames(vapply(r$borrowing$prior_ess, `[[`, 0, "value"), vapply(r$borrowing$prior_ess, `[[`, "", "definition"))
# the list counts current-control patients (sigma = the current-control sd); the PS-weighted-SD scale is kept beside it
cmp("continuous ELIR ESS vs RBesT::ess(sigma = current-control SD)", ess["elir"], suppressMessages(RBesT::ess(sp, "elir", sigma = sd(yc2))), 1e-8)
cmp("continuous ELIR ESS on the PS prior's own scale vs RBesT::ess(sigma = PS-weighted SD)", cd$prior_ess_own_scale$values[[1]]$value,
    suppressMessages(RBesT::ess(sp, "elir", sigma = RBesT::sigma(hp))), 1e-8)
finish()
