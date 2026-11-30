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
# and beta_prior$sd are in data units; null means the article's choices relative to the historical reference scale:
# tau ~ HalfNormal(sigma_h / 2) and an intercept prior N(beta_prior$mean, (100 sigma_h)^2) (the article itself uses
# N(0, sigma^2) for the Crohn data). The fitted mixture keeps RBesT's reference scale sigma_h = sqrt(sum n / sum 1/se^2).
fit_map_mixture_normal <- function(hn, params, execution)
  map_fit_cached(list("normal", hn, map_settings(params, c("tau_prior", "beta_prior", "n_components", "mcmc"))),   # 14_engine_rmap.R
                 function() fit_map_mixture_normal_uncached(hn, params, execution), execution$seed)

fit_map_mixture_normal_uncached <- function(hn, params, execution) {
  need_package("RBesT"); need_package("rstan")
  sigma_h <- hist_sigma_ref(hn)
  tau <- params$tau_prior %||% list()
  tau_scale <- tau$scale %||% (sigma_h / 2)
  bp <- params$beta_prior %||% list()
  bp_mean <- bp$mean %||% 0
  bp_sd <- bp$sd %||% (100 * sigma_h)
  Nc <- as.integer(params$n_components %||% 3)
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
       tau_prior = list(dist = tau$dist %||% "HalfNormal", scale = tau_scale), beta_prior = list(mean = bp_mean, sd = bp_sd))
}

engine_rmap_rbest_normal <- function(dataset, params, estimand, execution, rules = list()) {
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("RMAP requires at least one historical study")
  w_rob <- params$robust_weight %||% 0.2
  if (w_rob < 0 || w_rob > 1) stop("robust_weight must lie in [0, 1]")
  n_rob <- params$robust_n %||% 1
  if (n_rob <= 0) stop("robust_n must be > 0")
  cc <- arm_normal(dataset$current$control)
  fm <- fit_map_mixture_normal(hn, params, execution)
  map_mix <- fm$map_mix
  m_rob <- params$robust_mean %||% unname(summary(map_mix)["mean"])
  prior <- if (w_rob > 0) suppressMessages(RBesT::robustify(map_mix, weight = w_rob, mean = m_rob, n = n_rob, sigma = fm$sigma_h)) else map_mix
  post <- suppressMessages(RBesT::postmix(prior, m = cc$mean, se = cc$se))
  K <- ncol(post); has_rob <- w_rob > 0
  out <- assemble_from_control_normal_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  post_inf_w <- if (has_rob) 1 - unname(post[1, K]) else 1
  rob_sd <- fm$sigma_h / sqrt(n_rob)
  rob_desc <- if (has_rob) sprintf("robust component N(%.6g, %.6g^2) = RBesT robustify(mean = %.6g, n = %g, sigma = %.4g) with prespecified weight %g", m_rob, rob_sd, m_rob, n_rob, fm$sigma_h, w_rob) else "no robust component (robust_weight = 0, plain MAP)"
  tau_sum <- tryCatch(as.list(fm$summary$tau[1, ]), error = function(e) NULL)
  sref <- sigma_ref(dataset)
  pe <- prior_ess_normal(prior, sref, fm$sigma_h, "the historical reference SD (RBesT sigma of the MAP fit)")
  out$borrowing <- list(
    prior_ess = pe$prior_ess,
    weight = list(value = 1 - w_rob, definition = "rmap_prespecified_informative_weight",
                  note = sprintf("%s; posterior informative weight %.4g (reported separately in conflict_diagnostics)", rob_desc, post_inf_w)),
    conflict_diagnostics = list(posterior_informative_weight = post_inf_w, posterior_informative_weight_definition = "rmap_posterior_informative_weight",
                                tau_posterior = tau_sum, tau_prior = fm$tau_prior, beta_prior = fm$beta_prior, sigma_historical = fm$sigma_h,
                                n_mixture_components_map = ncol(map_mix), max_rhat = fm$max_rhat,
                                # the MAP prior alone (before robustification), in current-control patients and on RBesT's scale
                                map_ess = ess_all_normal(map_mix, sref), map_ess_own_scale = ess_all_normal(map_mix, fm$sigma_h),
                                prior_ess_own_scale = pe$own_scale),
    prior_description = sprintf("MAP prior from %d historical studies (normal random effects on the mean, tau ~ %s(%.4g), intercept ~ N(%g, %.4g^2)), %d-component normal mixture%s",
                                hn$H, fm$tau_prior$dist, fm$tau_prior$scale, fm$beta_prior$mean, fm$beta_prior$sd, ncol(map_mix),
                                if (has_rob) sprintf(", robustified with weight %g on N(%.6g, %.6g^2)", w_rob, m_rob, rob_sd) else ""),
    control_prior_mixture = normal_components(prior, "map", "robust", if (has_rob) 1 else 0))
  warns <- character()
  if (hn$H < 3) warns <- c(warns, sprintf("only %d historical stud%s: between-study heterogeneity tau is driven by its prior", hn$H, if (hn$H == 1) "y" else "ies"))
  if (is.finite(fm$max_rhat) && fm$max_rhat > 1.05) warns <- c(warns, sprintf("gMAP max Rhat = %.3f (> 1.05): MCMC may not have converged", fm$max_rhat))
  out$warnings <- warns
  out$engine <- engine_meta("RBesT", "RBesT", "gMAP(gaussian)/automixfit/robustify/postmix")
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
  ip_type <- params$informative_prior %||% "pooled_normal"
  map_info <- NULL
  if (identical(ip_type, "pooled_normal")) {
    prec <- sum(1 / hn$se^2)
    m_pool <- sum(hn$mean / hn$se^2) / prec
    if_prior <- RBesT::mixnorm(informative = c(1, m_pool, sqrt(1 / prec)), sigma = sigma_h)
    if_desc <- sprintf("pooled historical N(%.6g, %.6g^2)", m_pool, sqrt(1 / prec))
  } else if (identical(ip_type, "map")) {
    fm <- fit_map_mixture_normal(hn, params, execution)
    if_prior <- fm$map_mix; map_info <- list(max_rhat = fm$max_rhat, n_components = ncol(fm$map_mix))
    if_desc <- sprintf("MAP prior (%d components) from %d studies", ncol(fm$map_mix), hn$H)
  } else stop("informative_prior must be 'pooled_normal' or 'map' for a continuous endpoint")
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
  pe <- prior_ess_normal(prior, sigma_ref(dataset), sigma_h, "the historical reference SD")
  out$borrowing <- list(
    prior_ess = pe$prior_ess,
    weight = list(value = w, definition = "sam_data_dependent_weight",
                  note = sprintf("w = 1/(1+R%s), R = %.4g from the summary-data LRT with theta_h = %.6g, delta = %g, current-control mean %.6g, n %g, sd %.4g; this weight depends on the current data",
                                 if (odds == 1) "" else sprintf(" / %g", odds), R, theta_h, delta, cc$mean, cc$n, cc$sd)),
    conflict_diagnostics = c(list(likelihood_ratio_R = R, theta_h = theta_h, delta = delta, method = method_w,
                                  prior_odds = odds, informative_prior = if_desc,
                                  nf_prior = nf_desc, posterior_informative_weight = 1 - unname(post[1, ncol(post)]),
                                  prior_ess_own_scale = pe$own_scale), map_info),
    prior_description = sprintf("SAM prior: %s mixed with %s, data-dependent weight %.4g", if_desc, nf_desc, w),
    control_prior_mixture = normal_components(prior, "informative", "vague", 1))
  out$warnings <- character()
  out$engine <- engine_meta("SAMprior", "SAMprior", "SAM_weight.normMix/SAM_prior.normMix + RBesT::postmix")
  out
}
