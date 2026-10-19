source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B6 — PS-adjusted commensurate prior. Smoke test, round 1 (2026-10-19).
#
# Chosen code on this Mac: psBayesborrow 1.1.0 (CRAN binary; ships its 12 Stan models precompiled, so no compilation).
# Pipeline = psmatch() (PS matching of the external pool to the current trial) -> commensurate.bin() / commensurate.t2e().
# psborrow2 (the official Genentech route; PS weights column + borrowing_hierarchical_commensurate) needs CmdStan and is
# the Rockfish route; it is NOT run here. Its tau is a precision on the control-baseline difference; psBayesborrow's tau is
# a standard deviation (gammaCC ~ normal(gammaEC, tau), tau ~ half-normal(0, scale) or half-Cauchy(0, scale)).
#
# Data: simulated here. Current trial 100 treated + 50 concurrent controls; external pool 300 controls with shifted
# covariates (cov1 mean +0.4, cov2 prevalence 0.55 vs 0.40). Three covariates: cov1 ~ N(mu, 1), cov2 ~ Bernoulli,
# cov3 ~ N(0, 1). Binary outcome: logit P(y=1) = -1 + 0.5 cov1 + 0.5 cov2 - 0.3 cov3 + log(1.8) treat (no outcome drift).
# Survival outcome (same subjects): exponential, log-hazard -3 + 0.3 cov1 + 0.3 cov2 - 0.2 cov3 + log(0.7) treat,
# administrative censoring at uniform(12, 36). 50 external controls are selected by 1:1 optimal PS matching to the
# treated arm, as in the package's own examples (method.whomatch = "conc.treat", method.matching = "optimal").
# MCMC: 2 chains x 600 iterations (300 warmup), fixed seed. This is a smoke test, not an inference-quality run.
row_id <- "B6"; chosen <- "psBayesborrow"; pkg <- "psBayesborrow"
res <- tryCatch({
  suppressPackageStartupMessages({ library(psBayesborrow); library(survival) })
  set.seed(20261019)
  gen <- function(n, study, treat, mu1, p2) {
    data.frame(study = study, treat = treat, cov1 = rnorm(n, mu1), cov2 = rbinom(n, 1, p2), cov3 = rnorm(n))
  }
  d <- rbind(gen(100, 1, 1, 0, 0.40), gen(50, 1, 0, 0, 0.40), gen(300, 0, 0, 0.4, 0.55))
  lp_b <- -1 + 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + log(1.8) * d$treat
  d$y <- rbinom(nrow(d), 1, plogis(lp_b))
  t_ev <- rexp(nrow(d), exp(-3 + 0.3 * d$cov1 + 0.3 * d$cov2 - 0.2 * d$cov3 + log(0.7) * d$treat))
  fu <- runif(nrow(d), 12, 36)
  d$time <- pmin(t_ev, fu); d$status <- as.integer(t_ev <= fu)
  rownames(d) <- NULL

  ## ---- PS matching (psBayesborrow::psmatch, which calls MatchIt / optmatch) ---------------------------
  pm <- psmatch(study ~ cov1 + cov2 + cov3, data = d, n.EC = 50, method.whomatch = "conc.treat",
                method.matching = "optimal", method.psorder = NULL)
  dm <- rbind(d[d$study == 1, ], d[pm$subjid.EC, ])
  smd <- function(x, g) (mean(x[g == 1]) - mean(x[g == 0])) / sqrt((var(x[g == 1]) + var(x[g == 0])) / 2)
  smd_before <- sapply(c("cov1", "cov2", "cov3"), function(v) smd(d[[v]], d$study))
  smd_after  <- sapply(c("cov1", "cov2", "cov3"), function(v) smd(dm[[v]], dm$study))

  ## ---- binary: commensurate prior (half-normal 0.5 and half-Cauchy 2.0 on the SD tau) + fences --------
  mb <- list(list(prior = "noborrow"), list(prior = "fullborrow"),
             list(prior = "normal", scale = 0.5), list(prior = "cauchy", scale = 2.0))
  fb <- commensurate.bin(y ~ cov1 + cov2 + cov3, data = dm, method.borrow = mb, chains = 2, iter = 600,
                         alternative = "greater", sig.level = 0.025, seed = 101)
  th <- fb$theta
  tau_b <- sapply(c("normal0.5", "cauchy2"), function(m) median(rstan::extract(fb$stan.obj[[m]], "tau")$tau))
  ## independent check: the no-borrow and full-borrow Stan models have flat priors, so their posterior means must sit
  ## close to the logistic-regression MLE (current trial only / current + matched external pooled)
  mle_nb <- glm(y ~ treat + cov1 + cov2 + cov3, family = binomial, data = dm[dm$study == 1, ])
  mle_fb <- glm(y ~ treat + cov1 + cov2 + cov3, family = binomial, data = dm)
  dnb <- abs(th$noborrow[1] - coef(mle_nb)["treat"]) / sqrt(vcov(mle_nb)["treat", "treat"])
  dfb <- abs(th$fullborrow[1] - coef(mle_fb)["treat"]) / sqrt(vcov(mle_fb)["treat", "treat"])
  stopifnot(dnb < 0.5, dfb < 0.5, all(is.finite(unlist(th[1, -1]))))

  ## ---- time-to-event: Weibull PH commensurate model ----------------------------------------------------
  ft <- commensurate.t2e(Surv(time, status) ~ cov1 + cov2 + cov3, data = dm,
                         method.borrow = list(list(prior = "noborrow"), list(prior = "normal", scale = 0.5)),
                         chains = 2, iter = 600, alternative = "less", sig.level = 0.025, seed = 102)
  cox_nb <- coxph(Surv(time, status) ~ treat + cov1 + cov2 + cov3, data = dm[dm$study == 1, ])
  stopifnot(all(is.finite(unlist(ft$theta[1, -1]))))
  ndiv <- function(fit) sapply(fit$stan.obj, function(s) sum(rstan::get_divergent_iterations(s)))
  div_b <- ndiv(fb); div_t <- ndiv(ft)

  list(status = "ok",
       summary = sprintf("psmatch + commensurate.bin/.t2e ran (precompiled Stan). Binary log-OR mean: noborrow %.3f, fullborrow %.3f, normal0.5 %.3f, cauchy2 %.3f (truth %.3f); flat-prior fits within %.2f / %.2f MLE-SE of glm; t2e log-HR noborrow %.3f, normal0.5 %.3f (truth %.3f)",
                         th$noborrow[1], th$fullborrow[1], th$normal0.5[1], th$cauchy2[1], log(1.8), dnb, dfb,
                         ft$theta$noborrow[1], ft$theta$normal0.5[1], log(0.7)),
       numbers = list(n_CT = 100, n_CC = 50, n_ECpool = 300, n_EC_matched = 50,
                      smd_before = as.list(smd_before), smd_after = as.list(smd_after),
                      binary_logOR_mean = as.list(unlist(th[1, -1])), binary_logOR_sd = as.list(unlist(th[3, -1])),
                      binary_reject = as.list(unlist(fb$reject[1, -1])), binary_tau_sd_median = as.list(tau_b),
                      glm_logOR_noborrow = unname(coef(mle_nb)["treat"]), glm_logOR_fullborrow = unname(coef(mle_fb)["treat"]),
                      check_noborrow_diff_in_mle_se = unname(dnb), check_fullborrow_diff_in_mle_se = unname(dfb),
                      t2e_logHR_mean = as.list(unlist(ft$theta[1, -1])), t2e_logHR_sd = as.list(unlist(ft$theta[3, -1])),
                      cox_logHR_noborrow = unname(coef(cox_nb)["treat"]),
                      divergent_transitions_binary = as.list(div_b), divergent_transitions_t2e = as.list(div_t),
                      truth = list(logOR = log(1.8), logHR = log(0.7)),
                      mcmc = list(chains = 2, iter = 600, warmup = 300, seeds = c(101, 102))))
}, error = function(e) list(status = "failed", summary = "smoke test errored", numbers = list(), error = conditionMessage(e)))
smoke_write(row_id, chosen, pkg, res$status, res$summary, res$numbers, error = res$error)
