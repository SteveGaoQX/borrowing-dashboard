source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A10 LEAP — smoke test of hdbayes::glm.leap (the only implementation; CmdStan via instantiate, so it cannot run on
# this Mac). Correct as written for Rockfish (rockfish/env.sh), where hdbayes is installed against CmdStan.
#
# Why this example is NOT the shared 20/80, 15/60, 25/90, 13/30, 18/30 count example: LEAP is not identifiable for
# i.i.d. Bernoulli outcomes without covariates (Alt et al. 2024) — with only an intercept, the historical likelihood
# depends on (gamma, p_2) only through gamma * p_1 + (1 - gamma) * p_2, so the exchangeability probability gamma is
# not separately identified from the non-exchangeable class rate p_2 (its posterior is driven by the prior). The
# smoke example therefore adds a continuous covariate x: logit p = -1 + 0.8 x + 0.5 treat; in the historical data 30%
# of subjects come from a shifted class (intercept + 1.5), so the expected posterior of gamma = probs[1] is about 0.7.
row <- "A10"; chosen <- "hdbayes::glm.leap"; pkg <- "hdbayes"
if (!requireNamespace("hdbayes", quietly = TRUE)) {
  smoke_write(row, chosen, pkg, "not_run",
              "hdbayes is not installed on this machine (needs CmdStan + cmdstanr + compiled models); run on Rockfish",
              error = "hdbayes not installed here (CmdStan); run on Rockfish")
  quit(save = "no")
}
res <- tryCatch({
  suppressPackageStartupMessages({ library(hdbayes); library(posterior) })
  set.seed(20261019)
  mk <- function(n, treat, shift = rep(0, n)) {
    x <- rnorm(n); eta <- -1 + 0.8 * x + 0.5 * treat + shift
    data.frame(y = rbinom(n, 1, plogis(eta)), treat = treat, x = x)
  }
  curr <- mk(60, rep(c(0, 1), each = 30))
  nh <- 230; shifted <- rbinom(nh, 1, 0.3)
  hist <- mk(nh, rep(0, nh), shift = 1.5 * shifted)
  fit <- glm.leap(formula = y ~ treat + x, family = binomial("logit"), data.list = list(curr, hist), K = 2,
                  prob.conc = c(1, 1), beta.mean = 0, beta.sd = 10, gamma.lower = 0, gamma.upper = 1,
                  chains = 2, iter_warmup = 500, iter_sampling = 500, seed = 20261019, refresh = 0)
  s <- summarise_draws(fit, "mean", "sd", ~quantile(.x, c(0.025, 0.975)), "rhat")
  g <- s[s$variable == "probs[1]", ]; tr <- s[s$variable == "treat", ]
  list(status = "ok",
       summary = sprintf("glm.leap ran; posterior mean gamma (probs[1]) %.3f (simulated exchangeable fraction %.3f); treat coefficient %.3f",
                         g$mean, 1 - mean(shifted), tr$mean),
       numbers = list(gamma_post_mean = g$mean, gamma_post_sd = g$sd, simulated_exchangeable_fraction = 1 - mean(shifted),
                      treat_coef_mean = tr$mean, treat_coef_sd = tr$sd, max_rhat = max(s$rhat, na.rm = TRUE),
                      settings = "K = 2, prob.conc (1,1), beta ~ N(0, 10), gamma in [0,1], 2 chains x 500 warmup + 500 draws, seed 20261019"))
}, error = function(e) list(status = "failed", summary = "hdbayes::glm.leap smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
