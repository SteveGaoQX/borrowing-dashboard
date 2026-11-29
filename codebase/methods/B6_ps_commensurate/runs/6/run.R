# B6 runs/6: psborrow2's PS-weighting route on the smoke-test data (binary and survival).
#   Rscript run.R [outdir]        (about 10 minutes; needs CmdStan)
# Data: the smoke-test / runs/2 generator (seed 20261019): trial 100 treated + 50 controls, external pool of 300
# controls with shifted covariates. Unlike runs/1-4 (psBayesborrow: PS matching, 50 external controls kept), all 300
# external controls enter, each with a PS weight, as in psborrow2's vignette (runs/5):
#   PS = P(trial | cov1, cov2, cov3) from a logistic regression on all 450 patients; external weight = PS / (1 - PS)
#   (odds weight, targets the trial population), divided by its maximum; trial patients weight 1.
# psborrow2 multiplies each patient's log-likelihood by the weight. Fits: borrowing_none, borrowing_full (weighted
# pooling) and the hierarchical commensurate prior with precision ~ Gamma(0.5, 0.125) (strong) and Gamma(0.001, 0.001)
# (the vignette's vague prior); 4 chains x 5000 draws (2500 warmup).
# Checks:
#   (a) fences: borrowing_none vs glm / survreg on the trial only, borrowing_full vs glm / survreg on trial + external
#       with the same case weights (weighted maximum likelihood): |posterior mean - MLE| <= 0.1 MLE-SE;
#   (b) both commensurate fits lie between the two fences (2 MCSE).
args <- commandArgs(TRUE); outdir <- if (length(args) >= 1) args[1] else "."
suppressPackageStartupMessages({ library(survival); library(psborrow2); library(cmdstanr); library(posterior); library(jsonlite) })
set.seed(20261019)
gen <- function(n, study, treat, mu1, p2) data.frame(study = study, treat = treat, cov1 = rnorm(n, mu1), cov2 = rbinom(n, 1, p2), cov3 = rnorm(n))
d <- rbind(gen(100, 1, 1, 0, 0.40), gen(50, 1, 0, 0, 0.40), gen(300, 0, 0, 0.4, 0.55))
d$y <- rbinom(nrow(d), 1, plogis(-1 + 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + log(1.8) * d$treat))
t_ev <- rexp(nrow(d), exp(-3 + 0.3 * d$cov1 + 0.3 * d$cov2 - 0.2 * d$cov3 + log(0.7) * d$treat))
fu <- runif(nrow(d), 12, 36)
d$time <- pmin(t_ev, fu); d$status <- as.integer(t_ev <= fu)
d$yc <- 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + 0.4 * d$treat + rnorm(nrow(d))
rownames(d) <- NULL
d$ext <- as.integer(d$study == 0)
ps <- fitted(glm(study ~ cov1 + cov2 + cov3, family = binomial, data = d))
d$w <- 1
d$w[d$ext == 1] <- (ps / (1 - ps))[d$ext == 1]
d$w[d$ext == 1] <- d$w[d$ext == 1] / max(d$w[d$ext == 1])
d$cnsr <- 1 - d$status
write.csv(d, file.path(outdir, "input_data.csv"), row.names = FALSE)
w_ext <- d$w[d$ext == 1]
ess_ext <- sum(w_ext)^2 / sum(w_ext^2)
cat(sprintf("external weights: mean %.3f, min %.3f, Kish ESS %.1f of 300\n", mean(w_ext), min(w_ext), ess_ext))

mat <- as.matrix(d[, c("y", "time", "cnsr", "treat", "ext", "cov1", "cov2", "cov3", "w")])
mle <- function(ep, dat, wts = NULL) {
  dat$wt <- if (is.null(wts)) 1 else wts
  if (ep == "binary") {
    g <- suppressWarnings(glm(y ~ treat + cov1 + cov2 + cov3, family = binomial, data = dat, weights = wt))
    return(c(coef(g)[["treat"]], sqrt(vcov(g)["treat", "treat"])))
  }
  g <- survreg(Surv(time, status) ~ treat + cov1 + cov2 + cov3, data = dat, dist = "weibull", weights = wt)
  b <- coef(g)[["treat"]]; sc <- g$scale; V <- vcov(g); idx <- c("treat", "Log(scale)")
  grad <- c(-1 / sc, b / sc)
  c(-b / sc, sqrt(drop(t(grad) %*% V[idx, idx] %*% grad)))
}
fit_one <- function(ep, borrowing, seed) {
  outcome <- if (ep == "binary") outcome_bin_logistic(binary_var = "y", baseline_prior = prior_normal(0, 1000), weight_var = "w") else
    outcome_surv_weibull_ph(time_var = "time", cens_var = "cnsr", shape_prior = prior_exponential(0.001),
                            baseline_prior = prior_normal(0, 1000), weight_var = "w")
  a <- create_analysis_obj(data_matrix = mat, outcome = outcome, borrowing = borrowing,
                           treatment = treatment_details(trt_flag_col = "treat", trt_prior = prior_normal(0, 1000)),
                           covariates = add_covariates(covariates = c("cov1", "cov2", "cov3"), priors = prior_normal(0, 1000)),
                           quiet = TRUE)
  fit <- mcmc_sample(a, iter_warmup = 2500, iter_sampling = 5000, chains = 4, seed = seed)
  dr <- fit$draws("beta_trt"); dg <- fit$diagnostic_summary(quiet = TRUE)
  out <- list(mean = mean(dr), sd = sd(dr), mcse_mean = unname(mcse_mean(dr)), rhat = unname(rhat(dr)),
              ess_bulk = unname(ess_bulk(dr)), divergent = sum(dg$num_divergent))
  if ("tau" %in% fit$metadata()$stan_variables) out$tau_median <- median(fit$draws("tau"))
  out
}
res <- list(versions = list(psborrow2 = as.character(packageVersion("psborrow2")), cmdstan = cmdstan_version()),
            weights = list(rule = "external: PS/(1-PS) divided by its maximum; trial: 1", mean_external = mean(w_ext),
                           min_external = min(w_ext), kish_ess_external = ess_ext, n_external = length(w_ext)))
for (ep in c("binary", "survival")) {
  s0 <- if (ep == "binary") 600 else 700
  fits <- list(
    none = fit_one(ep, borrowing_none(ext_flag_col = "ext"), s0 + 1),
    full = fit_one(ep, borrowing_full(ext_flag_col = "ext"), s0 + 2),
    hcp_gamma_0.5_0.125 = fit_one(ep, borrowing_hierarchical_commensurate(ext_flag_col = "ext", tau_prior = prior_gamma(0.5, 0.125)), s0 + 3),
    hcp_gamma_0.001_0.001 = fit_one(ep, borrowing_hierarchical_commensurate(ext_flag_col = "ext", tau_prior = prior_gamma(0.001, 0.001)), s0 + 4))
  m_none <- mle(ep, d[d$ext == 0, ]); m_full <- mle(ep, d, d$w)
  fence <- list(none = list(post = fits$none$mean, mle = m_none[1], mle_se = m_none[2], diff_in_mle_se = abs(fits$none$mean - m_none[1]) / m_none[2]),
                full = list(post = fits$full$mean, mle = m_full[1], mle_se = m_full[2], diff_in_mle_se = abs(fits$full$mean - m_full[1]) / m_full[2]))
  fence$pass <- fence$none$diff_in_mle_se <= 0.1 && fence$full$diff_in_mle_se <= 0.1
  lo <- min(fits$none$mean, fits$full$mean); hi <- max(fits$none$mean, fits$full$mean)
  between <- sapply(c("hcp_gamma_0.5_0.125", "hcp_gamma_0.001_0.001"), function(k) {
    tol <- 2 * sqrt(fits[[k]]$mcse_mean^2 + max(fits$none$mcse_mean, fits$full$mcse_mean)^2)
    fits[[k]]$mean >= lo - tol && fits[[k]]$mean <= hi + tol })
  res[[ep]] <- list(fits = fits, fences = fence, commensurate_between_fences = as.list(between))
  cat(sprintf("\n%s: none %.4f (MLE %.4f, %.3f SE) | full %.4f (weighted MLE %.4f, %.3f SE) | hcp strong %.4f (tau med %.3g, div %d) | hcp vague %.4f (tau med %.3g, div %d) | between %s\n",
              ep, fits$none$mean, m_none[1], fence$none$diff_in_mle_se, fits$full$mean, m_full[1], fence$full$diff_in_mle_se,
              fits$hcp_gamma_0.5_0.125$mean, fits$hcp_gamma_0.5_0.125$tau_median, fits$hcp_gamma_0.5_0.125$divergent,
              fits$hcp_gamma_0.001_0.001$mean, fits$hcp_gamma_0.001_0.001$tau_median, fits$hcp_gamma_0.001_0.001$divergent,
              paste(between, collapse = "/")))
}
write_json(res, file.path(outdir, "actual.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
