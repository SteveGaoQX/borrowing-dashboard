# B6 runs/5: the PS-weighting route of psborrow2, reproduced from its vignette "2. Matching and Weighting Application
# with Dynamic Borrowing" (match_weight_02_application, psborrow2 0.0.5.1): hierarchical commensurate prior on the
# external-control baseline, IPTW (ATT) weights as subject weights, exponential and Weibull-PH outcomes.
#   Rscript run.R [outdir]      (needs CmdStan; about 2 minutes)
# Data: data_with_weights.csv from the psborrow2 GitHub repository (vignettes/original/, commit ffc40c76), copied here;
# sha256 in input.json. Code copied from the vignette chunks; only the output collection is ours.
args <- commandArgs(TRUE); outdir <- if (length(args) >= 1) args[1] else "."
suppressPackageStartupMessages({ library(psborrow2); library(cmdstanr); library(posterior); library(jsonlite) })
d <- read.csv("data_with_weights.csv")
d$cnsr <- 1 - d$event
d <- d[, sapply(d, class) %in% c("numeric", "integer")]
d$ext <- 1 - d$indicator
d$norm.weights <- d$invprob_weights
d$norm.weights[d$ext == 1] <- d$norm.weights[d$ext == 1] / max(d$norm.weights[d$ext == 1])
d <- as.matrix(d)
niter <- 10000
borrowing <- borrowing_hierarchical_commensurate(ext_flag_col = "ext", tau_prior = prior_gamma(0.001, 0.001))
treatment <- treatment_details(trt_flag_col = "group", trt_prior = prior_normal(0, 1000))
outcomes <- list(
  exponential = outcome_surv_exponential(time_var = "time", cens_var = "cnsr", baseline_prior = prior_normal(0, 1000),
                                         weight_var = "norm.weights"),
  weibull_ph = outcome_surv_weibull_ph(time_var = "time", cens_var = "cnsr", shape_prior = prior_exponential(1),
                                       baseline_prior = prior_normal(0, 1000), weight_var = "norm.weights"))
res <- list()
for (nm in names(outcomes)) {
  a <- create_analysis_obj(data_matrix = d, outcome = outcomes[[nm]], borrowing = borrowing, treatment = treatment)
  fit <- mcmc_sample(a, iter_warmup = round(niter / 3), iter_sampling = niter, chains = 3, seed = 123)
  s <- as.data.frame(fit$summary(NULL, "mean", "median", "sd", "mad", ~ quantile(.x, probs = c(0.05, 0.95)),
                                 "rhat", "ess_bulk", "mcse_mean", "mcse_sd"))
  q <- as.data.frame(summarize_draws(fit$draws(), ~ quantile(.x, probs = c(0.025, 0.975))))
  s <- merge(s, q, by = "variable", sort = FALSE)
  diag <- fit$diagnostic_summary(quiet = TRUE)
  res[[nm]] <- list(summary = s, divergent = sum(diag$num_divergent), max_treedepth_hits = sum(diag$num_max_treedepth))
}
res$versions <- list(psborrow2 = as.character(packageVersion("psborrow2")), cmdstanr = as.character(packageVersion("cmdstanr")),
                     cmdstan = cmdstan_version(), R = R.version.string)
write_json(res, file.path(outdir, "actual_raw.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE, dataframe = "rows")
for (nm in c("exponential", "weibull_ph")) { cat("\n==", nm, "  divergent:", res[[nm]]$divergent, "\n"); print(res[[nm]]$summary, digits = 4) }
