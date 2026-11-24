# B6 runs/1: aligned cross-check of the two commensurate-prior implementations, psBayesborrow 1.1.0 (rstan) and
# psborrow2 0.0.5.1 (CmdStan): same data, same model, all three endpoints.
#   Rscript run.R <binary|continuous|survival|all> [outdir] [seed_offset]   (all: about 20 minutes; needs rstan and CmdStan)
#   seed_offset (default 0) is added to every Stan seed: used once to repeat the binary comparison with fresh seeds.
#
# Model (both packages): linear predictor gamma_source + theta * treat + beta' x, covariate coefficients beta shared by
# current and external controls, current-control intercept ~ Normal(external intercept, sigma); flat priors on theta,
# beta, the external intercept and the nuisance parameter (psBayesborrow: improper flat; psborrow2: Normal(0, sd 1000),
# outcome SD half-normal(0, 1000), Weibull shape exponential(rate 0.001)).
#   binary: logistic; continuous: normal with common outcome SD; survival: Weibull PH, hazard shape * t^(shape-1) *
#   exp(linear predictor) (psBayesborrow writes it as weibull(shape, exp(-lp / shape)), the same density).
# The packages put the borrowing prior on different scales: psBayesborrow on the SD sigma (half-normal or half-Cauchy
# only), psborrow2 on the precision 1 / sigma^2. We align them by importance reweighting:
#   psborrow2:     precision ~ Gamma(shape 0.5, rate b)   <=>  p(sigma) = Gamma(sigma^-2; 0.5, b) * 2 sigma^-3
#   psBayesborrow: sigma ~ half-Cauchy(scale 1), reweighted to that density. The weight
#                  w(sigma) = sigma^-2 exp(-b / sigma^2) (1 + sigma^2) is bounded, so the estimates have finite variance.
# Two targets: b = 0.125 (mode of sigma 0.35: strong borrowing) and b = 2 (mode 1.41: weak borrowing). Check: posterior
# mean and SD of theta agree within 2 Monte Carlo SE (psborrow2: posterior::mcse_mean / mcse_sd; psBayesborrow
# reweighted: batch means, 20 batches per chain).
# Data: the runs/2 design (seed 20261019, same generator and draw order as runs/2/run.R; trial 100 T + 50 C, 50
# PS-matched external controls); the PS step is done once and both packages see the same 200 patients.
args <- commandArgs(TRUE); which_ep <- if (length(args) >= 1) args[1] else "all"; outdir <- if (length(args) >= 2) args[2] else "."
seed_offset <- if (length(args) >= 3) as.integer(args[3]) else 0L
suppressPackageStartupMessages({ library(psBayesborrow); library(survival); library(rstan); library(psborrow2); library(cmdstanr)
  library(posterior); library(jsonlite) })
set.seed(20261019)
gen <- function(n, study, treat, mu1, p2) data.frame(study = study, treat = treat, cov1 = rnorm(n, mu1), cov2 = rbinom(n, 1, p2), cov3 = rnorm(n))
d <- rbind(gen(100, 1, 1, 0, 0.40), gen(50, 1, 0, 0, 0.40), gen(300, 0, 0, 0.4, 0.55))
d$y <- rbinom(nrow(d), 1, plogis(-1 + 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + log(1.8) * d$treat))
t_ev <- rexp(nrow(d), exp(-3 + 0.3 * d$cov1 + 0.3 * d$cov2 - 0.2 * d$cov3 + log(0.7) * d$treat))
fu <- runif(nrow(d), 12, 36)
d$time <- pmin(t_ev, fu); d$status <- as.integer(t_ev <= fu)
d$yc <- 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + 0.4 * d$treat + rnorm(nrow(d))
rownames(d) <- NULL
pm <- psmatch(study ~ cov1 + cov2 + cov3, data = d, n.EC = 50, method.whomatch = "conc.treat",
              method.matching = "optimal", method.psorder = NULL)
dm <- rbind(d[d$study == 1, ], d[pm$subjid.EC, ])
stopifnot(nrow(dm) == 200)
write.csv(dm, file.path(outdir, "input_data.csv"), row.names = FALSE)

S <- 1; B <- c(0.125, 2); chains <- 4
seeds <- list(binary = c(psb = 401, p2 = 501), continuous = c(psb = 411, p2 = 511), survival = c(psb = 421, p2 = 521))
mat <- as.matrix(data.frame(y = dm$y, yc = dm$yc, time = dm$time, cnsr = 1 - dm$status, trt = dm$treat,
                            ext = as.integer(dm$study == 0), cov1 = dm$cov1, cov2 = dm$cov2, cov3 = dm$cov3))
run_endpoint <- function(ep) {
  sd <- seeds[[ep]] + seed_offset
  ## psBayesborrow: half-Cauchy(S) on sigma, 4 chains x 20000 (10000 warmup)
  mb <- list(list(prior = "cauchy", scale = S))
  f <- switch(ep,
    binary = commensurate.bin(y ~ cov1 + cov2 + cov3, data = dm, method.borrow = mb, chains = chains, iter = 20000,
                              alternative = "greater", sig.level = 0.025, seed = sd[["psb"]]),
    continuous = commensurate.cont(yc ~ cov1 + cov2 + cov3, data = dm, method.borrow = mb, chains = chains, iter = 20000,
                                   alternative = "greater", sig.level = 0.025, seed = sd[["psb"]]),
    survival = commensurate.t2e(Surv(time, status) ~ cov1 + cov2 + cov3, data = dm, method.borrow = mb, chains = chains,
                                iter = 20000, alternative = "less", sig.level = 0.025, seed = sd[["psb"]]))
  so <- f$stan.obj[[1]]
  arr <- rstan::extract(so, pars = c("theta", "tau"), permuted = FALSE)
  div_psb <- sum(sapply(rstan::get_sampler_params(so, inc_warmup = FALSE), function(x) sum(x[, "divergent__"])))
  raw_psb <- rstan::summary(so, pars = "theta")$summary
  reweight <- function(b) {
    th <- arr[, , "theta"]; sg <- arr[, , "tau"]
    lw <- dgamma(sg^-2, shape = 0.5, rate = b, log = TRUE) + log(2) - 3 * log(sg) - log(2 / (pi * S * (1 + (sg / S)^2)))
    w <- exp(lw - max(lw))
    est <- function(th, w) { m <- sum(w * th) / sum(w); c(mean = m, sd = sqrt(sum(w * (th - m)^2) / sum(w))) }
    all <- est(c(th), c(w))
    nb <- 20; n <- nrow(th); idx <- split(seq_len(n), cut(seq_len(n), nb, labels = FALSE))
    bm <- do.call(rbind, lapply(seq_len(ncol(th)), function(ch) do.call(rbind, lapply(idx, function(ii) est(th[ii, ch], w[ii, ch])))))
    list(mean = unname(all["mean"]), sd = unname(all["sd"]),
         mcse_mean = sd(bm[, "mean"]) / sqrt(nrow(bm)), mcse_sd = sd(bm[, "sd"]) / sqrt(nrow(bm)),
         kish_ess = sum(w)^2 / sum(w^2), draws = length(w))
  }
  ## psborrow2: Gamma(0.5, b) on the precision, 4 chains x 10000 (5000 warmup)
  outcome <- switch(ep,
    binary = outcome_bin_logistic(binary_var = "y", baseline_prior = prior_normal(0, 1000)),
    continuous = outcome_cont_normal(continuous_var = "yc", baseline_prior = prior_normal(0, 1000),
                                     std_dev_prior = prior_half_normal(0, 1000)),
    survival = outcome_surv_weibull_ph(time_var = "time", cens_var = "cnsr", shape_prior = prior_exponential(0.001),
                                       baseline_prior = prior_normal(0, 1000)))
  fit_psb2 <- function(b, seed) {
    a <- create_analysis_obj(
      data_matrix = mat, outcome = outcome,
      borrowing = borrowing_hierarchical_commensurate(ext_flag_col = "ext", tau_prior = prior_gamma(0.5, b)),
      treatment = treatment_details(trt_flag_col = "trt", trt_prior = prior_normal(0, 1000)),
      covariates = add_covariates(covariates = c("cov1", "cov2", "cov3"), priors = prior_normal(0, 1000)),
      quiet = TRUE)
    fit <- mcmc_sample(a, iter_warmup = 5000, iter_sampling = 10000, chains = chains, seed = seed)
    dr <- fit$draws("beta_trt")
    dg <- fit$diagnostic_summary(quiet = TRUE)
    list(mean = mean(dr), sd = sd(dr), mcse_mean = unname(mcse_mean(dr)), mcse_sd = unname(mcse_sd(dr)),
         rhat = unname(rhat(dr)), ess_bulk = unname(ess_bulk(dr)), divergent = sum(dg$num_divergent))
  }
  out <- list(psBayesborrow_proposal = list(prior = "half-Cauchy on sigma", scale = S, chains = chains, iter = 20000,
                                            seed = sd[["psb"]], divergent = div_psb,
                                            unweighted_theta = list(mean = raw_psb[1, "mean"], sd = raw_psb[1, "sd"],
                                                                    rhat = raw_psb[1, "Rhat"], n_eff = raw_psb[1, "n_eff"])),
              targets = list())
  for (i in seq_along(B)) {
    b <- B[i]; p1 <- reweight(b); p2 <- fit_psb2(b, sd[["p2"]] + i - 1)
    zm <- abs(p1$mean - p2$mean) / sqrt(p1$mcse_mean^2 + p2$mcse_mean^2)
    zs <- abs(p1$sd - p2$sd) / sqrt(p1$mcse_sd^2 + p2$mcse_sd^2)
    out$targets[[sprintf("gamma_0.5_%g", b)]] <- list(precision_prior = sprintf("Gamma(shape 0.5, rate %g)", b),
      psBayesborrow_reweighted = p1, psborrow2 = p2, z_mean = zm, z_sd = zs, pass = unname(zm <= 2 && zs <= 2))
    cat(sprintf("%-10s b = %-6g psBayesborrow (rw) mean %.4f (%.4f) sd %.4f (%.4f) KishESS %.0f | psborrow2 mean %.4f (%.4f) sd %.4f (%.4f) div %d | z %.2f / %.2f\n",
                ep, b, p1$mean, p1$mcse_mean, p1$sd, p1$mcse_sd, p1$kish_ess, p2$mean, p2$mcse_mean, p2$sd, p2$mcse_sd, p2$divergent, zm, zs))
  }
  cat(ep, "psBayesborrow divergent:", div_psb, "of", chains * 10000, "\n")
  out
}
eps <- if (which_ep == "all") c("binary", "continuous", "survival") else which_ep
res <- list(versions = list(psBayesborrow = as.character(packageVersion("psBayesborrow")), rstan = as.character(packageVersion("rstan")),
                            psborrow2 = as.character(packageVersion("psborrow2")), cmdstan = cmdstan_version()))
for (ep in eps) res[[ep]] <- run_endpoint(ep)
write_json(res, file.path(outdir, paste0(if (which_ep == "all") "actual" else sprintf("actual_%s", which_ep),
                                  if (seed_offset != 0) sprintf("_seed%+d", seed_offset) else "", ".json")),
           auto_unbox = TRUE, digits = 8, pretty = TRUE)
