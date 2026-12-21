# Meta-analytic-predictive prior (RBesT): gMAP -> automixfit -> (robustify) -> postmix.

# Fixed-history simulation (R/80_simulate.R): the MAP prior depends on the historical data only, so the simulator
# memoises the fit per (endpoint, study-level history, MAP settings) and reuses it across replicates and configurations.
# Inactive unless options(borrowengines.map_cache = <environment>) is set: an analysis always fits its own MAP prior.
# An entry records the seed it was fitted with and its key; a frozen cache (a prefit file loaded by the simulator,
# exec/prefit_map.R) refuses to fit a prior it does not hold.
map_fit_cached <- function(key, fit, seed = NULL, legacy = TRUE, missing_note = "") {
  cache <- getOption("borrowengines.map_cache")
  if (!is.environment(cache)) return(fit())
  k <- map_cache_name(key)
  if (legacy && !exists(k, envir = cache, inherits = FALSE)) {
    for (old in map_legacy_keys(key)) {
      if (!exists(map_cache_name(old), envir = cache, inherits = FALSE)) next
      v <- get(map_cache_name(old), envir = cache, inherits = FALSE)
      used <- v$tau_prior$scale
      if (is.null(used) || identical(as.numeric(used), as.numeric(key[[3]]$tau_prior$scale %||% used))) return(v)
    }
  }
  if (!exists(k, envir = cache, inherits = FALSE)) {
    if (isTRUE(cache$.frozen)) stop(paste0("this history and these MAP settings are not in the prefit MAP cache (exec/prefit_map.R)", missing_note), call. = FALSE)
    v <- fit(); v$cache_key <- key; v$fit_seed <- seed
    assign(k, v, envir = cache)
  }
  get(k, envir = cache, inherits = FALSE)
}

map_cache_name <- function(key) paste(deparse(key, control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17")), collapse = "")

# Prefit files written before RMAP 1.3 / 1.4 stored a default MAP setting as NULL, meaning the default of that time:
# n_components 3 on both endpoints and, binary, tau_prior HalfNormal(0.5). A key that asks for exactly those values also
# matches such an entry (the same fit), so frozen caches from earlier runs still serve the benchmarks that pin them.
# Since map_with_defaults() fills both before every key, a NULL in a key can no longer mean anything else; main never
# had a version that fitted the new defaults under a NULL key. The binary fit also records its tau prior, checked here.
map_legacy_keys <- function(key) {
  s <- key[[3]]
  nc_forms <- list(s["n_components"])
  if (identical(as.numeric(s$n_components), 3)) nc_forms <- c(nc_forms, list(list(n_components = NULL)))
  # the tau prior as asked, in the spellings an entry may carry (dist written out, before or after scale, or implied), and NULL when it is
  # exactly the old binary default
  tau <- s$tau_prior; tau_forms <- list(s["tau_prior"])
  if (is.list(tau) && all(names(tau) %in% c("dist", "scale")) && identical(tau$dist %||% "HalfNormal", "HalfNormal") && !is.null(tau$scale)) {
    tau_forms <- c(tau_forms, list(list(tau_prior = list(dist = "HalfNormal", scale = tau$scale))),
                   list(list(tau_prior = list(scale = tau$scale, dist = "HalfNormal"))), list(list(tau_prior = list(scale = tau$scale))))
    if (identical(key[[1]], "binomial") && identical(as.numeric(tau$scale), 0.5)) tau_forms <- c(tau_forms, list(list(tau_prior = NULL)))
  }
  # continuous: before RMAP 1.6 a missing intercept sd meant 100 sigma_h, now written sd: "wide", and a missing prior
  # meant N(0, (100 sigma_h)^2); {mean: m, sd: "wide"} also finds an entry stored as {mean: m}, and as NULL when m = 0
  bp_forms <- list(s["beta_prior"])
  bp <- s$beta_prior
  if (identical(key[[1]], "normal") && is.list(bp) && setequal(names(bp), c("mean", "sd")) && is.numeric(bp$mean) && length(bp$mean) == 1 &&
      identical(bp$sd, "wide")) {
    bp_forms <- c(bp_forms, list(list(beta_prior = list(mean = bp$mean))))
    if (bp$mean == 0) bp_forms <- c(bp_forms, list(list(beta_prior = NULL)), list(list(beta_prior = list())))
  }
  # and a centre-0 prior with a numeric sd was also written {sd: s} (the centre defaulted to 0)
  if (identical(key[[1]], "normal") && is.list(bp) && setequal(names(bp), c("mean", "sd")) && is.numeric(bp$mean) && length(bp$mean) == 1 &&
      bp$mean == 0 && is.numeric(bp$sd))
    bp_forms <- c(bp_forms, list(list(beta_prior = list(sd = bp$sd))))
  out <- list(); seen <- map_cache_name(key)
  for (nc in nc_forms) for (tp in tau_forms) for (bf in bp_forms) {
    s2 <- s
    s2["n_components"] <- list(nc$n_components); s2["tau_prior"] <- list(tp$tau_prior)
    if ("beta_prior" %in% names(s)) s2["beta_prior"] <- list(bf$beta_prior)
    k2 <- key; k2[[3]] <- s2; nm <- map_cache_name(k2)
    if (nm %in% seen) next
    seen <- c(seen, nm); out[[length(out) + 1]] <- k2
  }
  out
}

# The settings an entry was fitted with: an entry from before RMAP 1.3 / 1.4 stored a default as NULL, which meant
# n_components 3 and, binary, tau_prior HalfNormal(0.5) (the fitters now fill NULL with the new defaults). A binary
# fit that recorded its tau prior (`recorded_tau`) is refitted with that one.
map_settings_as_fitted <- function(endpoint, s, recorded_tau = NULL) {
  if (is.null(s$n_components)) s["n_components"] <- list(3L)
  if (identical(endpoint, "binomial") && is.null(s$tau_prior))
    s["tau_prior"] <- list(if (!is.null(recorded_tau)) recorded_tau else list(dist = "HalfNormal", scale = 0.5))
  s
}

map_settings <- function(params, keys) setNames(lapply(keys, function(k) params[[k]]), keys)

# Fill the MAP settings whose engine defaults changed (tau_prior HalfNormal(0.5) -> 1 in RMAP 1.3, n_components 3 -> 4 in
# RMAP 1.4) before the cache key is built, so that a cache entry fitted under the old defaults (key NULL) never answers
# for the new ones. SAM with informative_prior = map passes the old values and keeps its earlier behaviour.
map_with_defaults <- function(params, tau_scale = 1, n_components = 4L) {
  if (is.null(params$tau_prior) && !is.null(tau_scale)) params$tau_prior <- list(dist = "HalfNormal", scale = tau_scale)
  if (is.null(params$n_components)) params$n_components <- n_components
  params
}

fit_map_mixture <- function(hc, params, execution) {
  params <- map_with_defaults(params)
  map_fit_cached(list("binomial", hc, map_settings(params, c("tau_prior", "n_components", "mcmc", "beta_prior_sd"))),
                 function() fit_map_mixture_uncached(hc, params, execution), execution$seed)
}

fit_map_mixture_uncached <- function(hc, params, execution) {
  need_package("RBesT"); need_package("rstan")
  # Default HalfNormal(1) on the logit scale: Schmidli et al. (2014) example and the RBesT binary vignette (control rates
  # between about 20% and 80%); HalfNormal(0.5) until register RMAP 1.3 (2026-12-18). fit_map_mixture() fills it first.
  tau <- params$tau_prior %||% list(dist = "HalfNormal", scale = 1)
  Nc <- as.integer(params$n_components %||% 4)   # at most 4 components, RBesT automixfit's default Nc = 1:4 (RMAP 1.4; 3 before)
  mc <- params$mcmc %||% list()
  hist_df <- data.frame(study = factor(hc$id), r = hc$x, n = hc$n)
  set.seed(execution$seed)
  map_mcmc <- RBesT::gMAP(cbind(r, n - r) ~ 1 | study, data = hist_df, family = binomial,
                          tau.dist = tau$dist %||% "HalfNormal", tau.prior = tau$scale,
                          beta.prior = params$beta_prior_sd %||% 2,
                          chains = as.integer(mc$chains %||% 4), iter = as.integer(mc$iter %||% 6000),
                          warmup = as.integer(mc$warmup %||% 2000))
  map_mix <- RBesT::automixfit(map_mcmc, Nc = seq_len(Nc))
  s <- tryCatch(summary(map_mcmc), error = function(e) NULL)
  # RBesT stores the maximum split R-hat in Rhat.max and leaves $fit NULL (the stanfit is not kept); reading $fit made
  # max_rhat always NA, so the convergence warning below could never fire (found by the round-1 code audit, 2026-10-19).
  rhat <- tryCatch(as.numeric(map_mcmc$Rhat.max), error = function(e) NA_real_)
  if (!length(rhat) || !is.finite(rhat)) rhat <- tryCatch(max(rstan::summary(map_mcmc$fit)$summary[, "Rhat"], na.rm = TRUE), error = function(e) NA_real_)
  list(map_mcmc = map_mcmc, map_mix = map_mix, summary = s, max_rhat = rhat, tau_prior = tau)
}

mixture_components <- function(mix, label_informative = "map", label_robust = "robust", n_robust = 0) {
  K <- ncol(mix)
  lapply(seq_len(K), function(k) list(weight = unname(mix[1, k]), a = unname(mix[2, k]), b = unname(mix[3, k]),
                                      component = if (k > K - n_robust) label_robust else paste0(label_informative, "_", k)))
}

ess_all <- function(mix) {
  if (isTRUE(getOption("borrowengines.skip_ess", FALSE))) return(list())
  lapply(c("elir", "moment", "morita"), function(m) {
    v <- tryCatch(unname(RBesT::ess(mix, method = m)), error = function(e) NA_real_)
    list(value = v, definition = m)
  })
}

# Robust component by RBesT's own rule (robustify.betaMix): mean robust_mean with a + b = 2, i.e. Beta(2m, 2(1 - m));
# m = 0.5 gives the uniform Beta(1, 1), the only centre allowed for binary (see rmap_check_robust_component). Until
# 2026-10-25 the engine ignored robust_mean and copied estimand$control_vague_prior (the anchors' vague prior) into the
# robust component; Steve chose the RBesT rule.
rmap_robustify <- function(map_mix, robust_weight, robust_mean) {
  if (robust_weight <= 0) return(map_mix)
  RBesT::robustify(map_mix, weight = robust_weight, mean = robust_mean)
}

# The ELIR ESS that every result reports is undefined when a Beta parameter is below 1 (RBesT::ess refuses it), and the
# RBesT rule gives one below 1 for every robust_mean other than 0.5. So for the binary endpoint robust_mean is fixed at 0.5
# (Steve, 2026-10-25): the register allows only 0.5, and this check refuses anything else before the MCMC for callers
# that bypass the register. The continuous endpoint (engine_rmap_rbest_normal) has no such restriction: its robust
# component is the unit-information normal RBesT builds around robust_mean, whose ELIR ESS is always defined.
rmap_check_robust_component <- function(robust_weight, robust_mean) {
  if (robust_weight <= 0) return(invisible(TRUE))
  ab <- unname(RBesT::robustify(RBesT::mixbeta(c(1, 1, 1)), weight = robust_weight, mean = robust_mean)[2:3, 2])
  if (any(ab < 1))
    stop(sprintf(paste("robust_mean = %g: the RBesT rule gives the robust component Beta(%g, %g), which has a parameter below 1,",
                       "so the ELIR ESS that every result reports is undefined (RBesT::ess refuses it).",
                       "For the binary endpoint robust_mean is fixed at 0.5, the uniform Beta(1, 1)."),
                 robust_mean, ab[1], ab[2]), call. = FALSE)
  invisible(TRUE)
}

# One historical study (RMAP 1.7, Steve 2026-12-20): no MAP. With a single study the between-study SD tau rests on its
# prior alone and the MAP prior is very wide (binary, tau ~ HalfNormal(1), 100 patients at 30%: MAP ESS 8.9, against 102
# for the study itself), so the study is used directly as the informative component, Beta(1 + x_h, 1 + n_h - x_h) (the
# Mix50 construction: robustified as usual). This is not a meta-analytic-predictive prior; results say so.
# The direct prior goes through the MAP cache under its own endpoint tag, so a fixed-history simulation records it among
# its MAP priors (sim_map_priors, the digest certification compares) and a frozen cache prefit before RMAP 1.7, which
# holds a MAP prior fitted to the one study instead, refuses rather than letting the run use another prior unnoticed.
# No legacy keys: no earlier entry is this prior.
RMAP_SINGLE_STUDY_MISSING <- "; with one historical study RMAP 1.7 uses the study directly, and a cache prefit before RMAP 1.7 holds a MAP prior fitted to that study instead: prefit the cache again"
rmap_single_study_binary <- function(hc) {
  map_fit_cached(list("binomial_single_study", hc, list()),
                 function() list(map_mix = RBesT::mixbeta(c(1, 1 + hc$x, 1 + hc$n - hc$x)), summary = NULL, max_rhat = NA_real_, tau_prior = NULL, single_study = TRUE),
                 legacy = FALSE, missing_note = RMAP_SINGLE_STUDY_MISSING)
}

engine_rmap_rbest <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_rmap_rbest_normal(dataset, params, estimand, execution, rules))  # 22_engines_continuous.R
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("RMAP requires at least one historical study")
  cov <- rmap_try_covariates(dataset, params, estimand, execution, rules)   # 38_engine_rmap_hdbayes.R
  if (length(cov)) return(cov)
  w_rob <- params$robust_weight %||% 0.2
  if (!is.numeric(w_rob) || length(w_rob) != 1 || !is.finite(w_rob) || w_rob < 0 || w_rob > 1) stop("robust_weight must lie in [0, 1]")
  m_rob <- params$robust_mean %||% 0.5
  rmap_check_robust_component(w_rob, m_rob)
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  fm <- if (hc$H == 1) rmap_single_study_binary(hc) else fit_map_mixture(hc, params, execution)
  map_mix <- fm$map_mix
  prior <- rmap_robustify(map_mix, w_rob, m_rob)
  post <- RBesT::postmix(prior, r = xc, n = nc)
  K <- ncol(post); n_rob <- if (w_rob > 0) 1 else 0
  rob_ab <- if (n_rob) unname(prior[2:3, ncol(prior)]) else c(NA_real_, NA_real_)
  rob_desc <- if (n_rob) sprintf("robust component Beta(%g, %g) = RBesT robustify(mean = %g) with prespecified weight %g", rob_ab[1], rob_ab[2], m_rob, w_rob) else if (isTRUE(fm$single_study)) "no robust component (robust_weight = 0, the study's own prior only)" else "no robust component (robust_weight = 0, plain MAP)"
  out <- assemble_from_control_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  post_inf_w <- if (n_rob) 1 - unname(post[1, K]) else 1
  tau_sum <- tryCatch(as.list(fm$summary$tau[1, ]), error = function(e) NULL)
  out$borrowing <- list(
    prior_ess = ess_all(prior),
    weight = list(value = 1 - w_rob, definition = "rmap_prespecified_informative_weight",
                  note = sprintf("%s; posterior informative weight %.4g (reported separately in conflict_diagnostics)", rob_desc, post_inf_w)),
    conflict_diagnostics = list(posterior_informative_weight = post_inf_w, posterior_informative_weight_definition = "rmap_posterior_informative_weight",
                                tau_posterior = tau_sum, tau_prior = fm$tau_prior, n_mixture_components_map = ncol(map_mix),
                                max_rhat = fm$max_rhat, map_ess = ess_all(map_mix)),
    prior_description = paste0(
      if (isTRUE(fm$single_study))
        sprintf("one historical study used directly as the informative component, Beta(1 + %g, 1 + %g - %g) (not a MAP prior: with one study the between-study SD would rest on its prior alone)", hc$x, hc$n, hc$x)
      else sprintf("MAP prior from %d historical studies (logit-normal random effects, tau ~ %s(%g)), %d-component Beta mixture",
                   hc$H, fm$tau_prior$dist %||% "HalfNormal", fm$tau_prior$scale, ncol(map_mix)),
      if (n_rob) sprintf(", robustified with weight %g on Beta(%g, %g) (RBesT robustify, mean %g)", w_rob, rob_ab[1], rob_ab[2], m_rob) else ""),
    control_prior_mixture = mixture_components(prior, "map", "robust", n_rob))
  warns <- character()
  if (hc$H == 1) warns <- c(warns, "one historical study: used directly as the informative component (Beta from its counts), not a MAP prior")
  if (hc$H == 2) warns <- c(warns, "only 2 historical studies: between-study heterogeneity tau is driven by its prior")
  if (is.finite(fm$max_rhat) && fm$max_rhat > 1.05) warns <- c(warns, sprintf("gMAP max Rhat = %.3f (> 1.05): MCMC may not have converged", fm$max_rhat))
  out$warnings <- c(attr(cov, "why"), warns)
  if (isTRUE(fm$single_study)) out$borrowing$conflict_diagnostics$max_rhat <- NULL   # no MCMC on this route
  out$engine <- engine_meta("RBesT", "RBesT", if (hc$H == 1) "mixbeta/robustify/postmix (one historical study used directly, no MCMC)" else "gMAP/automixfit/robustify/postmix")
  out
}
