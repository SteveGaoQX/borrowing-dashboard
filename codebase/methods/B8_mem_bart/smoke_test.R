source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B8 — MEM + BART causal borrowing (Boatman, Vock, Koopmeiners 2021, Stat Med 40(24):5115-5130). Smoke test, round 1
# (2026-10-19).
#
# Chosen code: borrowr 0.2.0, pate(estimator = "BART"). CRAN binary (its BART sampler is compiled C++ shipped in the
# binary; no compilation here). Continuous outcome only: pate() has no binary or survival option.
#
# Data: simulated here. Primary source = current randomized trial, n = 120 (1:1). Two supplemental sources of external
# controls only (treatment = 0): "ec_ok" (n = 150, same outcome model, covariates shifted) and "ec_bad" (n = 150, outcome
# shifted by +1.5, i.e. outcome drift that the covariates cannot explain). Three covariates x1 ~ N, x2 ~ Bernoulli,
# x3 ~ N; outcome y = 1 + x1 + 0.5 x1^2 + 0.5 x2 - 0.5 x3 + 1.0 trt + N(0, 1), so the true PATE in the primary source is
# 1.0. With 2 supplemental sources there are 4 MEMs (each source exchangeable with the primary or not); prior
# probability of exchangeability 0.5 per source (the package default, model_prior = "none").
# BART settings are reduced for speed: ntree = 50, nskip = 200, ndpost = 400, nprior = 50 (prior trees used for the
# marginal-likelihood estimate); a production run should use the package defaults (ntree = 200, nprior = 100,
# ndpost = 1000) or more.
row_id <- "B8"; chosen <- "borrowr"; pkg <- "borrowr"
res <- tryCatch({
  suppressPackageStartupMessages(library(borrowr))
  set.seed(20261019)
  gen <- function(n, src, trt, mu1, p2, shift) {
    x1 <- rnorm(n, mu1); x2 <- rbinom(n, 1, p2); x3 <- rnorm(n)
    y <- 1 + x1 + 0.5 * x1^2 + 0.5 * x2 - 0.5 * x3 + 1.0 * trt + shift + rnorm(n)
    data.frame(y = y, trt = trt, x1 = x1, x2 = x2, x3 = x3, src = src, stringsAsFactors = FALSE)
  }
  d <- rbind(gen(120, "primary", rep(0:1, 60), 0, 0.4, 0),
             gen(150, "ec_ok", 0, 0.3, 0.5, 0),
             gen(150, "ec_bad", 0, 0.3, 0.5, 1.5))
  fit <- pate(y ~ trt + x1 + x2 + x3, estimator = "BART", data = d, src_var = "src", primary_source = "primary",
              trt_var = "trt", exch_prob = c(0.5, 0.5), ndpost = 400, ntree = 50, nskip = 200, nprior = 50)
  pp <- fit$post_probs
  mems <- fit$MEMs
  ## fit$MEMs is sources x MEMs (1 = exchangeable with the primary source); P(source exchangeable | data) is the sum of
  ## the MEM posterior probabilities over the MEMs in which that source is exchangeable
  p_exch <- drop((1 * mems) %*% pp); names(p_exch) <- rownames(mems)
  ci <- quantile(fit$pate_post, c(0.025, 0.975))
  ## second estimator in the same package: Bayesian linear model. Expected to FAIL on this design: bayes_lm() fits each
  ## source separately for its marginal likelihood, and in a controls-only source the treatment column is constant, so
  ## the design is singular and the standardisation fallback divides by sd = 0 ("0 (non-NA) cases"). Recorded, not fatal.
  fit_lm <- tryCatch(pate(y ~ trt + x1 + I(x1^2) + x2 + x3, estimator = "bayesian_lm", data = d, src_var = "src",
                          primary_source = "primary", trt_var = "trt", exch_prob = c(0.5, 0.5), ndpost = 2000),
                     error = function(e) e)
  lm_err <- if (inherits(fit_lm, "error")) conditionMessage(fit_lm) else NA_character_
  p_exch_lm <- if (is.na(lm_err)) setNames(drop((1 * fit_lm$MEMs) %*% fit_lm$post_probs), rownames(fit_lm$MEMs)) else c(NA, NA, NA)
  lm_mean <- if (is.na(lm_err)) mean(fit_lm$pate_post) else NA_real_
  lm_sd <- if (is.na(lm_err)) sd(fit_lm$pate_post) else NA_real_
  ## independent reference: OLS on the primary source only (no borrowing)
  ols <- lm(y ~ trt + x1 + I(x1^2) + x2 + x3, data = d[d$src == "primary", ])
  stopifnot(is.finite(mean(fit$pate_post)), abs(sum(pp) - 1) < 1e-8, length(pp) == 4L)
  list(status = "ok",
       summary = sprintf("pate(BART) ran: PATE %.3f [%.3f, %.3f] (truth 1.0); P(exchangeable) ec_ok %.2f, ec_bad %.2f; OLS primary-only %.3f; bayesian_lm on controls-only sources: %s",
                         mean(fit$pate_post), ci[1], ci[2], p_exch["ec_ok"], p_exch["ec_bad"], coef(ols)["trt"],
                         if (is.na(lm_err)) sprintf("PATE %.3f", lm_mean) else paste("error:", lm_err)),
       numbers = list(n_primary = 120, n_ec_ok = 150, n_ec_bad = 150, true_pate = 1.0, drift_ec_bad = 1.5,
                      bart_pate_mean = mean(fit$pate_post), bart_pate_sd = sd(fit$pate_post),
                      bart_pate_ci95 = unname(ci), bart_post_prob_mems = unname(pp),
                      mems_columns = apply(1 * mems, 2, function(v) paste(paste0(rownames(mems), "=", v), collapse = ",")),
                      bart_p_exch = as.list(p_exch[c("ec_ok", "ec_bad")]),
                      bart_mem_pate_means = unname(colMeans(fit$mem_pate_post)),
                      lm_pate_mean = lm_mean, lm_pate_sd = lm_sd, lm_p_exch = as.list(unname(p_exch_lm[-1])), lm_error = lm_err,
                      ols_primary_only = unname(coef(ols)["trt"]), ols_primary_only_se = unname(sqrt(vcov(ols)["trt", "trt"])),
                      settings = list(ntree = 50, nskip = 200, ndpost = 400, nprior = 50, exch_prob = c(0.5, 0.5), seed = 20261019)))
}, error = function(e) list(status = "failed", summary = "smoke test errored", numbers = list(), error = conditionMessage(e)))
smoke_write(row_id, chosen, pkg, res$status, res$summary, res$numbers, error = res$error)
