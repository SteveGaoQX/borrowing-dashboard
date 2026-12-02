# B6 engine PROTOTYPE (not wired into the platform; codebase/methods/B6_ps_commensurate/ENGINE_PROPOSAL.md).
#   Rscript prototype.R [outdir]       (about 10 minutes; rstan, compiles ps_commensurate_logit.stan once)
# What it is: the model an engine for PS_COMMENSURATE would fit on a binary endpoint, with tau integrated out, with both
# PS routes: "weight" (all external controls, PS odds weights PS/(1-PS) divided by their maximum, as psborrow2's
# vignette) and "match" (a matched cohort, weights 1). It also returns the covariate-standardised control and treatment
# rates and their difference over the current trial's patients, the quantities the platform's other methods report.
# What it checks, against psborrow2 0.0.5.1 results already in the repository (same data, same priors):
#   weight route: runs/6 (smoke-test data, 450 patients), precision ~ Gamma(0.5, 0.125) and Gamma(0.001, 0.001);
#   match route:  runs/1 (the runs/2 matched cohort, 200 patients), Gamma(0.5, 0.125) and Gamma(0.5, 2), both seed sets.
# Tolerance: treatment log-OR posterior mean within 2 combined Monte Carlo SE; and the divergent transitions.
args <- commandArgs(TRUE); outdir <- if (length(args) >= 1) args[1] else "."
suppressPackageStartupMessages({ library(rstan); library(posterior); library(jsonlite) })
`%||%` <- function(a, b) if (is.null(a)) b else a
stan_file <- "ps_commensurate_logit.stan"
mod <- rstan::stan_model(stan_file, model_name = "ps_commensurate_logit", auto_write = TRUE)

ps_weights <- function(d, covariates) {
  ps <- fitted(glm(reformulate(covariates, "study"), family = binomial, data = d))
  w <- rep(1, nrow(d)); e <- d$study == 0
  w[e] <- (ps / (1 - ps))[e]; w[e] <- w[e] / max(w[e])
  w
}
fit_ps_commensurate <- function(d, covariates, w, tau_prior, seed, chains = 4, iter = 7500, warmup = 2500,
                                sd0 = 1000, sd_trt = 1000, sd_cov = 1000) {
  X <- as.matrix(d[covariates]); X <- sweep(X, 2, colMeans(X))   # common centring: leaves alpha_c - alpha_ext unchanged
  cur <- d$study == 1
  sd <- list(N = nrow(d), y = as.integer(d$y), trt = as.numeric(d$treat), ext = as.numeric(d$study == 0), P = ncol(X), X = X,
             w = as.numeric(w), N_cur = sum(cur), X_cur = X[cur, , drop = FALSE], mu0 = 0, sd0 = sd0, sd_trt = sd_trt,
             sd_cov = sd_cov, tau_a = tau_prior[1], tau_b = tau_prior[2], tau_fixed = 0)
  f <- suppressWarnings(rstan::sampling(mod, data = sd, chains = chains, iter = iter, warmup = warmup, seed = seed,
                                        refresh = 0, control = list(adapt_delta = 0.9)))
  dr <- posterior::as_draws_array(as.array(f, pars = c("beta_trt", "tau", "risk_difference", "p_control", "p_treatment")))
  bt <- posterior::subset_draws(dr, "beta_trt")
  div <- sum(sapply(rstan::get_sampler_params(f, inc_warmup = FALSE), function(x) sum(x[, "divergent__"])))
  rd <- posterior::subset_draws(dr, "risk_difference")
  list(mean = mean(bt), sd = sd(bt), mcse_mean = unname(posterior::mcse_mean(bt)), rhat = unname(posterior::rhat(bt)),
       ess_bulk = unname(posterior::ess_bulk(bt)), divergent = div, draws = chains * (iter - warmup),
       tau_median = median(posterior::subset_draws(dr, "tau")),
       risk_difference = list(mean = mean(rd), sd = sd(rd)),
       p_control_mean = mean(posterior::subset_draws(dr, "p_control")),
       p_treatment_mean = mean(posterior::subset_draws(dr, "p_treatment")))
}
cmp <- function(ours, ref_mean, ref_mcse) list(ours = ours, psborrow2 = list(mean = ref_mean, mcse_mean = ref_mcse),
  z_mean = abs(ours$mean - ref_mean) / sqrt(ours$mcse_mean^2 + ref_mcse^2))

r6 <- read_json(file.path("..", "runs", "6", "actual.json"))$binary$fits
r1 <- read_json(file.path("..", "runs", "1", "actual.json"))
covs <- c("cov1", "cov2", "cov3")
## weight route on the runs/6 data
d6 <- read.csv(file.path("..", "runs", "6", "input_data.csv"))
w6 <- ps_weights(d6, covs)
stopifnot(max(abs(w6 - d6$w)) < 1e-12)              # same weights as runs/6
res <- list(versions = list(rstan = as.character(packageVersion("rstan")), stan = rstan::stan_version()), checks = list())
res$checks$weight_gamma_0.5_0.125 <- cmp(fit_ps_commensurate(d6, covs, w6, c(0.5, 0.125), 801),
                                         r6$hcp_gamma_0.5_0.125$mean, r6$hcp_gamma_0.5_0.125$mcse_mean)
res$checks$weight_gamma_0.001_0.001 <- cmp(fit_ps_commensurate(d6, covs, w6, c(0.001, 0.001), 802),
                                           r6$hcp_gamma_0.001_0.001$mean, r6$hcp_gamma_0.001_0.001$mcse_mean)
res$checks$weight_gamma_0.001_0.001$psborrow2$divergent <- r6$hcp_gamma_0.001_0.001$divergent
## match route on the runs/1 cohort
d1 <- read.csv(file.path("..", "runs", "1", "input_data.csv"))
for (b in c(0.125, 2)) {
  key <- sprintf("gamma_0.5_%g", b)
  p2 <- r1$binary$targets[[key]]$psborrow2; p2b <- r1$`binary_seed+1000`$targets[[key]]$psborrow2
  ref_mean <- (p2$mean + p2b$mean) / 2; ref_mcse <- sqrt(p2$mcse_mean^2 + p2b$mcse_mean^2) / 2   # both psborrow2 seed sets
  res$checks[[paste0("match_", key)]] <- cmp(fit_ps_commensurate(d1, covs, rep(1, nrow(d1)), c(0.5, b), 810 + b * 8), ref_mean, ref_mcse)
}
for (k in names(res$checks)) {
  c0 <- res$checks[[k]]
  cat(sprintf("%-26s ours %.4f (%.4f) sd %.4f  psborrow2 %.4f (%.4f)  z %.2f  div %d/%d  rhat %.4f  tau med %.3g  RD %.4f\n",
              k, c0$ours$mean, c0$ours$mcse_mean, c0$ours$sd, c0$psborrow2$mean, c0$psborrow2$mcse_mean, c0$z_mean,
              c0$ours$divergent, c0$ours$draws, c0$ours$rhat, c0$ours$tau_median, c0$ours$risk_difference$mean))
  res$checks[[k]]$pass <- c0$z_mean <= 2 && c0$ours$divergent == 0
}
write_json(res, file.path(outdir, "prototype_result.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
