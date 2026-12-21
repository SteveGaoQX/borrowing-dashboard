# Continuous-endpoint engines, stage 1 (docs/design/CONTINUOUS_ENDPOINT.md). The binary entry points
# (engine_pp_fixed_analytic, engine_rmap_rbest, engine_sam_samprior) hand over here when dataset$endpoint$type is
# "continuous"; parameters come from the register's params_schema_by_endpoint$continuous (or the common schema).
# Arm SDs are treated as known (plug-in), so every likelihood is normal in the arm mean.

# ---- power prior with fixed a0 (NO_BORROW: a0 = 0, FULL_POOL: a0 = 1) ------------------------------------------------
# Control prior N(m*, s*^2): precision 1/s0^2 + sum_h a0_h n_h / sd_h^2, mean (m0/s0^2 + sum_h a0_h n_h ybar_h / sd_h^2) / precision.
pp_fixed_normal_prior <- function(hn, a0, vague) {
  prec <- 1 / vague$sd^2 + sum(a0 * hn$n / hn$sd^2)
  list(mean = (vague$mean / vague$sd^2 + sum(a0 * hn$n * hn$mean / hn$sd^2)) / prec, sd = sqrt(1 / prec))
}

engine_pp_fixed_normal <- function(dataset, params, estimand, execution, rules = list()) {
  hn <- hist_normal(dataset)
  a0 <- params$a0
  if (is.null(a0)) stop("PP_FIXED requires params$a0")
  if (!identical(params$engine %||% "analytic", "analytic")) stop("continuous PP_FIXED has only the analytic engine")
  a0 <- as.numeric(unlist(a0))
  if (any(a0 < 0 | a0 > 1)) stop("a0 must lie in [0, 1]")
  if (hn$H == 0) {
    a0 <- numeric(0)
  } else if (length(a0) == 1) {
    a0 <- rep(a0, hn$H)
  } else if (length(a0) != hn$H) stop("a0 must be a scalar or have one value per historical study")
  vague <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  pr <- pp_fixed_normal_prior(hn, a0, vague)
  cc <- arm_normal(dataset$current$control)
  post <- normal_update(pr$mean, pr$sd, cc$mean, cc$se)
  out <- assemble_from_control_normal_mixture(1, post$mean, post$sd, dataset, estimand, execution, rules, basis_control = "closed_form")
  sref <- sigma_ref(dataset)
  out$borrowing <- list(
    prior_ess = list(list(value = sref^2 / pr$sd^2, definition = "normal_precision_sigma_ref",
                          note = sprintf("prior precision in current-control patients: sigma_ref^2 / prior variance with sigma_ref = %.4g (current-control sd)", sref))),
    weight = list(value = if (hn$H) mean(a0) else 0, definition = "a0_fixed",
                  note = if (hn$H && length(unique(a0)) > 1) paste0("per-study a0: ", paste(sprintf("%s=%g", hn$id, a0), collapse = ", ")) else "common a0 for all historical studies"),
    prior_description = sprintf("control prior N(%.6g, %.6g^2) = N(%g, %g^2) x prod_h L_h^a0 (normal likelihood of each historical mean, arm SD known), a0 = %s",
                                pr$mean, pr$sd, vague$mean, vague$sd, if (hn$H) paste(signif(a0, 4), collapse = ",") else "n/a"),
    control_prior_mixture = list(list(weight = 1, mean = pr$mean, sd = pr$sd, component = "power_prior")))
  out$engine <- engine_meta("analytic", "borrowengines", "engine_pp_fixed_normal")
  out
}

# ---- MAP / robust MAP with RBesT's gaussian family ----------------------------------------------------------------------
# gMAP(cbind(mean, se) ~ 1 | study, weights = n, family = gaussian) as in RBesT's normal-endpoint article. tau_prior$scale
# and beta_prior$sd are in data units; null means tau ~ HalfNormal(sigma_h / 2) (the article's choice). The intercept
# prior N(beta_prior$mean, beta_prior$sd^2): RMAP (1.6) requires its centre, a number or "historical_mean" (the pooled mean
# of all historical patients, sum n_h mean_h / sum n_h), and its sd defaults to "unit_information" = sigma_h, the article's
# N(0, sigma^2) scale (engine_rmap_rbest_normal fills it); "wide" = 100 sigma_h. SAM with informative_prior = map keeps
# the earlier fill-in, mean 0 and sd 100 sigma_h. The fitted mixture keeps RBesT's reference scale sigma_h = sqrt(sum n / sum 1/se^2).
resolve_beta_prior_normal <- function(bp, hn, sigma_h) {
  bp <- bp %||% list()
  m <- bp$mean %||% 0
  mean_source <- if (identical(m, "historical_mean")) "historical_mean" else if (is.null(bp$mean)) "default 0 (SAM)" else "number"
  if (identical(m, "historical_mean")) m <- sum(hn$n * hn$mean) / sum(hn$n)
  if (!is.numeric(m) || length(m) != 1 || !is.finite(m)) stop("beta_prior$mean must be a number or \"historical_mean\"", call. = FALSE)
  s <- bp$sd %||% "wide"
  sd_source <- if (is.character(s)) s else "number"
  s <- if (identical(s, "unit_information")) sigma_h else if (identical(s, "wide")) 100 * sigma_h else s
  if (!is.numeric(s) || length(s) != 1 || !is.finite(s) || s <= 0)
    stop("beta_prior$sd must be a positive number, \"unit_information\" or \"wide\"", call. = FALSE)
  list(mean = m, sd = s, mean_source = mean_source, sd_source = sd_source)
}

fit_map_mixture_normal <- function(hn, params, execution) {
  params <- map_with_defaults(params, tau_scale = NULL)   # 14_engine_rmap.R; the continuous tau default (sigma_h / 2) is unchanged
  map_fit_cached(list("normal", hn, map_settings(params, c("tau_prior", "beta_prior", "n_components", "mcmc"))),   # 14_engine_rmap.R
                 function() fit_map_mixture_normal_uncached(hn, params, execution), execution$seed)
}

fit_map_mixture_normal_uncached <- function(hn, params, execution) {
  need_package("RBesT"); need_package("rstan")
  sigma_h <- hist_sigma_ref(hn)
  tau <- params$tau_prior %||% list()
  tau_scale <- tau$scale %||% (sigma_h / 2)
  bp <- resolve_beta_prior_normal(params$beta_prior, hn, sigma_h)
  bp_mean <- bp$mean; bp_sd <- bp$sd
  Nc <- as.integer(params$n_components %||% 4)   # at most 4 components, RBesT automixfit's default Nc = 1:4 (RMAP 1.4; 3 before)
  mc <- params$mcmc %||% list()
  hist_df <- data.frame(study = factor(hn$id, levels = hn$id), y = hn$mean, y_se = hn$se, n = hn$n)
  set.seed(execution$seed)
  map_mcmc <- suppressMessages(RBesT::gMAP(cbind(y, y_se) ~ 1 | study, weights = n, data = hist_df, family = gaussian,
                                           tau.dist = tau$dist %||% "HalfNormal", tau.prior = cbind(0, tau_scale),
                                           beta.prior = cbind(bp_mean, bp_sd),
                                           chains = as.integer(mc$chains %||% 4), iter = as.integer(mc$iter %||% 6000),
                                           warmup = as.integer(mc$warmup %||% 2000)))
  map_mix <- suppressMessages(RBesT::automixfit(map_mcmc, Nc = seq_len(Nc)))
  s <- tryCatch(summary(map_mcmc), error = function(e) NULL)
  rhat <- tryCatch(as.numeric(map_mcmc$Rhat.max), error = function(e) NA_real_)
  list(map_mcmc = map_mcmc, map_mix = map_mix, summary = s, max_rhat = rhat, sigma_h = sigma_h,
       tau_prior = list(dist = tau$dist %||% "HalfNormal", scale = tau_scale), beta_prior = bp)
}

# One historical study (RMAP 1.7, Steve 2026-12-20): no MAP; the study is used directly as the informative component,
# N(mean_h, sd_h^2 / n_h) with RBesT reference scale sigma = sd_h, then robustified as usual (see 14_engine_rmap.R).
rmap_single_study_normal <- function(hn) {   # cached as rmap_single_study_binary (14_engine_rmap.R)
  map_fit_cached(list("normal_single_study", hn, list()),
                 function() list(map_mix = RBesT::mixnorm(c(1, hn$mean, hn$se), sigma = hn$sd), summary = NULL, max_rhat = NA_real_,
                                 sigma_h = hn$sd, tau_prior = NULL, beta_prior = NULL, single_study = TRUE),
                 legacy = FALSE, missing_note = RMAP_SINGLE_STUDY_MISSING)
}

engine_rmap_rbest_normal <- function(dataset, params, estimand, execution, rules = list()) {
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("RMAP requires at least one historical study")
  cov <- rmap_try_covariates(dataset, params, estimand, execution, rules)   # 38_engine_rmap_hdbayes.R
  if (length(cov)) return(cov)
  w_rob <- params$robust_weight %||% 0.2
  if (w_rob < 0 || w_rob > 1) stop("robust_weight must lie in [0, 1]")
  n_rob <- params$robust_n %||% 1
  if (n_rob <= 0) stop("robust_n must be > 0")
  # the centre of the intercept prior has no default: the analyst chooses it (Steve, 2026-12-18; RMAP 1.6)
  if (is.null(params$beta_prior$mean))
    stop("RMAP on a continuous endpoint needs the centre of the prior on the MAP intercept: set beta_prior$mean to \"historical_mean\" (the pooled mean of all historical patients) or to a number in outcome units, or tell the planning agent how to choose it", call. = FALSE)
  if (is.null(params$beta_prior$sd)) params$beta_prior$sd <- "unit_information"
  cc <- arm_normal(dataset$current$control)
  single <- hn$H == 1
  fm <- if (single) rmap_single_study_normal(hn) else fit_map_mixture_normal(hn, params, execution)
  map_mix <- fm$map_mix
  # the intercept prior as this request resolves it (a cache hit may carry another spelling of the same prior); unused with one study
  bp_req <- if (single) NULL else resolve_beta_prior_normal(params$beta_prior, hn, fm$sigma_h)
  m_rob <- params$robust_mean %||% unname(summary(map_mix)["mean"])
  prior <- if (w_rob > 0) suppressMessages(RBesT::robustify(map_mix, weight = w_rob, mean = m_rob, n = n_rob, sigma = fm$sigma_h)) else map_mix
  post <- suppressMessages(RBesT::postmix(prior, m = cc$mean, se = cc$se))
  K <- ncol(post); has_rob <- w_rob > 0
  out <- assemble_from_control_normal_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  post_inf_w <- if (has_rob) 1 - unname(post[1, K]) else 1
  rob_sd <- fm$sigma_h / sqrt(n_rob)
  rob_desc <- if (has_rob) sprintf("robust component N(%.6g, %.6g^2) = RBesT robustify(mean = %.6g, n = %g, sigma = %.4g) with prespecified weight %g", m_rob, rob_sd, m_rob, n_rob, fm$sigma_h, w_rob) else if (single) "no robust component (robust_weight = 0, the study's own prior only)" else "no robust component (robust_weight = 0, plain MAP)"
  tau_sum <- tryCatch(as.list(fm$summary$tau[1, ]), error = function(e) NULL)
  out$borrowing <- list(
    prior_ess = lapply(ess_all_normal(prior, fm$sigma_h), function(e) c(e, list(note = if (single) sprintf("patients with the historical study's SD %.4g", fm$sigma_h) else sprintf("patients with the historical reference SD %.4g (RBesT sigma of the MAP fit)", fm$sigma_h)))),
    weight = list(value = 1 - w_rob, definition = "rmap_prespecified_informative_weight",
                  note = sprintf("%s; posterior informative weight %.4g (reported separately in conflict_diagnostics)", rob_desc, post_inf_w)),
    conflict_diagnostics = list(posterior_informative_weight = post_inf_w, posterior_informative_weight_definition = "rmap_posterior_informative_weight",
                                tau_posterior = tau_sum, tau_prior = fm$tau_prior, beta_prior = bp_req, sigma_historical = fm$sigma_h,
                                n_mixture_components_map = ncol(map_mix), max_rhat = fm$max_rhat, map_ess = ess_all_normal(map_mix, fm$sigma_h)),
    prior_description = paste0(
      if (single)
        sprintf("one historical study used directly as the informative component, N(%.6g, %.6g^2) (its mean and SE; not a MAP prior: with one study the between-study SD would rest on its prior alone; the intercept prior beta_prior is not used)", hn$mean, hn$se)
      else sprintf("MAP prior from %d historical studies (normal random effects on the mean, tau ~ %s(%.4g), intercept ~ N(%.6g, %.4g^2), centre %s), %d-component normal mixture",
                   hn$H, fm$tau_prior$dist, fm$tau_prior$scale, bp_req$mean, bp_req$sd,
                   if (identical(bp_req$mean_source, "historical_mean")) "the pooled mean of all historical patients" else "set by the analyst", ncol(map_mix)),
      if (has_rob) sprintf(", robustified with weight %g on N(%.6g, %.6g^2)", w_rob, m_rob, rob_sd) else ""),
    control_prior_mixture = normal_components(prior, "map", "robust", if (has_rob) 1 else 0))
  warns <- character()
  if (single) warns <- c(warns, "one historical study: used directly as the informative component (its mean and SE), not a MAP prior; the intercept prior beta_prior is not used")
  if (hn$H == 2) warns <- c(warns, "only 2 historical studies: between-study heterogeneity tau is driven by its prior")
  if (is.finite(fm$max_rhat) && fm$max_rhat > 1.05) warns <- c(warns, sprintf("gMAP max Rhat = %.3f (> 1.05): MCMC may not have converged", fm$max_rhat))
  out$warnings <- c(attr(cov, "why"), warns)
  if (single) out$borrowing$conflict_diagnostics$max_rhat <- NULL   # no MCMC on this route
  out$engine <- engine_meta("RBesT", "RBesT", if (single) "mixnorm/robustify/postmix (one historical study used directly, no MCMC)" else "gMAP(gaussian)/automixfit/robustify/postmix")
  out
}

# ---- SAM prior with SAMprior's normal mixture methods ------------------------------------------------------------------
# Informative prior: the pooled normal (precision-weighted historical means) or the MAP mixture. Weight w = 1/(1 + R) from
# SAMprior's summary-data likelihood-ratio test at margin delta with the current-control mean, n and sd. Non-informative
# component: SAMprior's default unit-information prior N(theta_h, sigma_h^2) unless nf_prior is given.
sam_normal_lrt <- function(theta_h, delta, m, n, sigma) {
  R1 <- -1 / 2 * ((n * delta * (delta - 2 * m + 2 * theta_h)) / sigma^2)
  R2 <- -1 / 2 * ((n * delta * (delta + 2 * m - 2 * theta_h)) / sigma^2)
  exp(max(R1, R2))
}

engine_sam_samprior_normal <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("SAMprior"); need_package("RBesT")
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("SAM requires at least one historical study")
  delta <- params$delta
  if (is.null(delta)) stop("SAM requires params$delta (clinically significant difference on the outcome-mean scale)")
  cc <- arm_normal(dataset$current$control)
  sigma_h <- hist_sigma_ref(hn)
  # SAM 1.5: the MAP prior by default with two or more historical studies (tau ~ HalfNormal(sigma_h / 2), the vignette's;
  # at most 4 components, as RMAP), the study itself with one; informative_prior = pooled_normal pools them instead
  ip_type <- params$informative_prior %||% if (hn$H >= 2) "map" else "pooled_normal"
  if (!ip_type %in% c("map", "pooled_normal")) stop("informative_prior must be 'pooled_normal' or 'map' for a continuous endpoint")
  map_info <- NULL; warns <- character()
  if (identical(ip_type, "map") && hn$H >= 2) {
    fm <- fit_map_mixture_normal(hn, map_with_defaults(params, tau_scale = NULL), execution)
    if_prior <- fm$map_mix; map_info <- list(max_rhat = fm$max_rhat, n_components = ncol(fm$map_mix))
    if_desc <- sprintf("MAP prior from %d historical studies (normal random effects on the mean, tau ~ %s(%.4g)), %d-component normal mixture",
                       hn$H, fm$tau_prior$dist %||% "HalfNormal", fm$tau_prior$scale, ncol(fm$map_mix))
    if (hn$H == 2) warns <- c(warns, "only 2 historical studies: between-study heterogeneity tau of the MAP prior is driven by its prior")
    if (is.finite(fm$max_rhat) && fm$max_rhat > 1.05) warns <- c(warns, sprintf("gMAP max Rhat = %.3f (> 1.05): MCMC may not have converged", fm$max_rhat))
  } else {
    prec <- sum(1 / hn$se^2)
    m_pool <- sum(hn$mean / hn$se^2) / prec
    if_prior <- RBesT::mixnorm(informative = c(1, m_pool, sqrt(1 / prec)), sigma = sigma_h)
    if_desc <- sprintf("%s N(%.6g, %.6g^2)", if (hn$H == 1) "historical" else "pooled historical", m_pool, sqrt(1 / prec))
    if (identical(ip_type, "map")) warns <- c(warns, "one historical study: used directly as the informative component (its mean and SE), not a MAP prior")
  }
  theta_h <- sum(if_prior[1, ] * if_prior[2, ])   # mixture mean
  # prior odds p(H0: no conflict) / p(H1) (Steve, 2026-10-28): SAMprior applies them only in its PPR weight,
  # w = 1 / (1 + R / prior_odds), which equals the LRT weight at odds 1, so odds 1 (the default) keeps method LRT
  odds <- params$prior_odds %||% 1
  if (!is.numeric(odds) || length(odds) != 1 || !is.finite(odds) || odds <= 0) stop("prior_odds must be a positive number")
  method_w <- if (odds == 1) "LRT" else "PPR"
  w <- suppressMessages(SAMprior::SAM_weight(if.prior = if_prior, theta.h = theta_h, method.w = method_w, prior.odds = odds,
                                             delta = delta, m = cc$mean, n = cc$n, sigma = cc$sd))
  w <- unname(as.numeric(w))
  nf <- params$nf_prior
  nf_prior <- if (is.null(nf)) RBesT::mixnorm(nf = c(1, theta_h, sigma_h), sigma = sigma_h) else RBesT::mixnorm(nf = c(1, nf$mean, nf$sd), sigma = sigma_h)
  nf_desc <- if (is.null(nf)) sprintf("unit-information N(%.6g, %.6g^2) (SAMprior default)", theta_h, sigma_h) else sprintf("N(%g, %g^2)", nf$mean, nf$sd)
  prior <- suppressMessages(SAMprior::SAM_prior(if.prior = if_prior, nf.prior = nf_prior, weight = w, sigma = sigma_h))
  post <- suppressMessages(RBesT::postmix(prior, m = cc$mean, se = cc$se))
  out <- assemble_from_control_normal_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  R <- sam_normal_lrt(theta_h, delta, cc$mean, cc$n, cc$sd)
  out$borrowing <- list(
    prior_ess = lapply(ess_all_normal(prior, sigma_h), function(e) c(e, list(note = sprintf("patients with the historical reference SD %.4g", sigma_h)))),
    weight = list(value = w, definition = "sam_data_dependent_weight",
                  note = sprintf("w = 1/(1+R%s), R = %.4g from the summary-data LRT with theta_h = %.6g, delta = %g, current-control mean %.6g, n %g, sd %.4g; this weight depends on the current data",
                                 if (odds == 1) "" else sprintf(" / %g", odds), R, theta_h, delta, cc$mean, cc$n, cc$sd)),
    conflict_diagnostics = c(list(likelihood_ratio_R = R, theta_h = theta_h, delta = delta, method = method_w,
                                  prior_odds = odds, informative_prior = if_desc,
                                  nf_prior = nf_desc, posterior_informative_weight = 1 - unname(post[1, ncol(post)])), map_info),
    prior_description = sprintf("SAM prior: %s mixed with %s, data-dependent weight %.4g", if_desc, nf_desc, w),
    control_prior_mixture = normal_components(prior, "informative", "vague", 1))
  out$warnings <- warns
  out$engine <- engine_meta("SAMprior", "SAMprior", "SAM_weight.normMix/SAM_prior.normMix + RBesT::postmix")
  out
}
