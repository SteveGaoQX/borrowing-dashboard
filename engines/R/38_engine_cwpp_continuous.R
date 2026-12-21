# Case-weighted power prior, continuous endpoint. The paper (Kwiatkowski et al. 2024) and the authors' code are survival
# only; the continuous version is the RWD_lang project's code (codebase/own_projects/RWD_lang/R/func/methods/
# bayes_ppp_func.R and weighted_lm.stan; Steve and Lang Lang's continuous study), used as written where it is general:
#   1. compute_post_param_gibbs(): Bayesian linear regression of the outcome on the covariates, trial controls only,
#      Gibbs sampler (beta ~ N(0, 10^6 I), 1/sigma^2 ~ Gamma(1, 1); 1,000 warmup, 2,000 kept, every 5th: 400 draws);
#   2. compute_bayes_ppp_w(): each external control's case weight = its Box p-value under N(x'beta_m, sigma_m^2),
#      averaged over the 400 draws (each p-value from K = 100 predictive draws); no shrinkage, no overall discount;
#   3. the weighted linear model y ~ N(beta0 + theta z + x'beta, sigma) with weight 1 for the trial and the case weight for
#      each external control, every record's whole log density weighted (sigma included); flat-ish priors; rstan, one
#      chain, 3,000 warmup, 5,000 iterations, every 10th kept (200 draws), as compute_bayes_ppp_estimator() runs it.
# Step 3 is compute_bayes_ppp_estimator()'s, rewritten for any number of covariates: the function and weighted_lm.stan
# take exactly two covariates named X and X_cat (and dplyr). cwpp_weighted_lm.stan is weighted_lm.stan with a
# covariate matrix in their place. theta, the treatment coefficient, is the mean difference (no interactions).

CWPP_CONT_CACHE <- new.env()
cwpp_cont_load <- function() {
  if (!is.null(CWPP_CONT_CACHE$e)) return(CWPP_CONT_CACHE$e)
  need_package("MASS")
  repo <- normalizePath(file.path(Sys.getenv("BORROWENGINES_ROOT", "."), ".."), mustWork = FALSE)
  f <- file.path(repo, "codebase", "own_projects", "RWD_lang", "R", "func", "methods", "bayes_ppp_func.R")
  if (!file.exists(f)) stop("bayes_ppp_func.R not found: ", f, call. = FALSE)
  e <- new.env(parent = globalenv())
  sys.source(f, envir = e)
  CWPP_CONT_CACHE$e <- e
  e
}

.cwpp_cont_stan_cache <- new.env(parent = emptyenv())
cwpp_cont_stan_model <- function() {
  if (!is.null(.cwpp_cont_stan_cache$model)) return(.cwpp_cont_stan_cache$model)
  file <- file.path(engines_root(), "inst", "stan", "cwpp_weighted_lm.stan")
  if (!file.exists(file)) stop("Stan program not found: ", file)
  need_package("rstan")
  .cwpp_cont_stan_cache$model <- rstan::stan_model(file = file, model_name = "cwpp_weighted_lm", auto_write = TRUE)
  .cwpp_cont_stan_cache$model
}

# The records: outcome, z (1 = current treatment), E (1 = external control) and the covariates as a matrix with columns
# x1..xp (the code indexes its parameter draws by these names). The same rules as cwpp_data_issues() in
# src/dynborrow/register; every external study is pooled into one external group.
cwpp_cont_records <- function(dataset) {
  if (is.null(dataset$participant_level)) stop("CWPP needs participant-level records with covariates", call. = FALSE)
  cols <- dataset$participant_level$columns
  labels <- unlist(cols$covariates)
  if (!length(labels)) stop("CWPP needs at least one covariate in the participant-level records", call. = FALSE)
  if (!length(dataset$historical %||% list())) stop("CWPP needs external (historical) controls", call. = FALSE)
  df <- read_participant_level(dataset)
  iss <- pl_issues(dataset, df)
  if (length(iss)) stop(paste(iss, collapse = "; "), call. = FALSE)
  src <- df[[cols$source]]; arm <- df[[cols$arm]]
  X <- matrix(vapply(labels, function(l) as.numeric(df[[l]]), numeric(nrow(df))), ncol = length(labels),
              dimnames = list(NULL, paste0("x", seq_along(labels))))
  z <- as.integer(src == "current" & arm == "treatment"); E <- as.integer(src == "historical")
  n <- c(treated = sum(z == 1), trial_control = sum(z == 0 & E == 0), external = sum(E == 1))
  if (any(n == 0)) stop("CWPP needs records of current treated patients, current controls and external controls", call. = FALSE)
  # the Gibbs sampler starts from the least-squares fit on the trial controls: it needs more controls than coefficients
  # and covariates that are not collinear among them
  Xc <- cbind(1, X[z == 0 & E == 0, , drop = FALSE])
  if (n[["trial_control"]] <= ncol(Xc) || qr(Xc)$rank < ncol(Xc))
    stop(sprintf("CWPP: the linear regression of the trial controls (%d records) on the intercept and %d covariate(s) cannot be fitted: it needs more controls than coefficients and covariates that are not collinear among the controls",
                 n[["trial_control"]], length(labels)), call. = FALSE)
  list(y = as.numeric(df[[cols$outcome]]), X = X, z = z, E = E, labels = labels, n = n)
}

engine_cwpp_continuous <- function(dataset, params, estimand, execution, rules = list()) {
  extra <- setdiff(names(params), c("engine"))
  if (length(extra))
    stop(sprintf("CWPP on a continuous endpoint takes no parameters (the RWD_lang code has none); %s apply to the survival version only",
                 paste(extra, collapse = ", ")), call. = FALSE)
  if (!is.null(params$engine) && !identical(params$engine, "rstan"))
    stop(sprintf("CWPP on a continuous endpoint has one engine, rstan (got '%s')", params$engine), call. = FALSE)
  bad <- setdiff(vapply(rules, function(r) as.character(r$quantity), ""), "mean_difference")
  if (length(bad))
    stop(sprintf("CWPP on a continuous endpoint reports mean_difference only; decision rule quantity not available: %s", paste(unique(bad), collapse = ", ")), call. = FALSE)
  e <- cwpp_cont_load()
  recs <- cwpp_cont_records(dataset)
  ctl <- recs$z == 0 & recs$E == 0; ext <- recs$E == 1
  seed <- execution$seed
  # steps 1 and 2 as the code runs them (compute_bayes_ppp_estimator passes the same seed to both and to Stan)
  post <- e$compute_post_param_gibbs(recs$y[ctl], recs$X[ctl, , drop = FALSE], seed = seed)
  a <- e$compute_bayes_ppp_w(recs$y[ext], recs$X[ext, , drop = FALSE], post, seed = seed)
  w <- ifelse(ext, 0, 1); w[ext] <- a
  stan_data <- list(N = length(recs$y), P = ncol(recs$X), y = recs$y, X = recs$X, z = recs$z, w = w)
  chains <- 1L; warmup <- 3000L; iter <- 5000L; thin <- 10L
  fit <- suppressWarnings(rstan::sampling(cwpp_cont_stan_model(), data = stan_data, chains = chains, warmup = warmup, iter = iter,
                                          thin = thin, seed = seed, verbose = FALSE, refresh = 0))
  cd <- stan_draws_by_chain(fit, c("theta", "sig"))
  theta <- cd$theta
  sm <- rstan::summary(fit, pars = c("theta", "beta0", "beta", "sig"))$summary
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  diag <- list(max_rhat = max(sm[, "Rhat"], na.rm = TRUE), min_n_eff = min(sm[, "n_eff"], na.rm = TRUE),
               divergent_transitions = sum(sapply(sp, function(m) sum(m[, "divergent__"]))),
               max_treedepth_hits = sum(sapply(sp, function(m) sum(m[, "treedepth__"] >= 10))),
               chains = chains, iter = iter, warmup = warmup, thin = thin, draws_retained = length(theta))
  level <- execution$credible_level %||% 0.95
  covs <- paste(recs$labels, collapse = ", ")
  md <- draw_summary(theta, level, basis = "mcmc")
  dp <- decision_probs(rules, list(mean_difference = theta), basis = "mcmc", chains = attr(cd, "chains"))
  # sigma of the trial-only fit, next to the weighted fit's: the weights multiply sigma's part of the log density too
  ols_sigma <- stats::sigma(stats::lm(recs$y[!ext] ~ recs$z[!ext] + recs$X[!ext, , drop = FALSE]))
  cdiag <- list(effect = sprintf("mean_difference = theta, the treatment coefficient of the weighted linear model with %s (no interactions, so it is also the mean difference); the external controls case-weighted", covs),
                covariates = recs$labels, n_treated = recs$n[["treated"]], n_trial_control = recs$n[["trial_control"]],
                n_external = recs$n[["external"]],
                case_weight = list(min = min(a), mean = mean(a), max = max(a), n_below_0.1 = sum(a < 0.1)),
                sigma_weighted_fit = mean(cd$sig), sigma_trial_only_least_squares = ols_sigma,
                weight_model = "Bayesian linear regression on the trial controls (Gibbs, 400 draws); Box p-value from 100 predictive draws per parameter draw, averaged; no shrinkage, no overall discount",
                mcmc = diag)
  list(estimates = list(mean_difference = md), decision_probabilities = dp,
       mc_se_mean_rd = mcse_mean_chains(theta, attr(cd, "chains")), n_draws = length(theta),
       borrowing = list(
         weight = list(value = mean(a), definition = "cwpp_mean_case_weight",
                       note = sprintf("mean case weight of the %d external controls: each one's Box p-value under the trial controls' linear regression, not shrunk or discounted; 1 = counted fully, 0 = not borrowed", recs$n[["external"]])),
         prior_description = sprintf("CWPP (continuous, RWD_lang code): %d external controls case-weighted by Box p-values against the trial controls' linear regression on %s", recs$n[["external"]], covs),
         conflict_diagnostics = cdiag),
       warnings = mcmc_warnings(diag),
       engine = engine_meta("rstan", "rstan", "compute_post_param_gibbs + compute_bayes_ppp_w (RWD_lang bayes_ppp_func.R) + sampling(cwpp_weighted_lm.stan)"))
}
