# SAM prior (Yang et al. 2023) via SAMprior: data-dependent mixture weight from a likelihood-ratio test
# of prior-data conflict at a clinically significant margin delta. With prior_odds (SAM 1.3, 2026-10-31, as the continuous
# SAM 1.2) the likelihood ratio R is divided by the prior odds p(H0: no conflict) / p(H1), SAMprior's posterior-
# probability-ratio weight w = 1 / (1 + R / prior_odds); odds 1 (the default) is the LRT weight, unchanged.
engine_sam_samprior <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_sam_samprior_normal(dataset, params, estimand, execution, rules))  # 22_engines_continuous.R
  need_package("SAMprior"); need_package("RBesT")
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("SAM requires at least one historical study")
  delta <- params$delta
  if (is.null(delta)) stop("SAM requires params$delta (clinically significant difference on the response-rate scale)")
  cp <- estimand$control_vague_prior
  nf <- params$nf_prior %||% list(dist = "beta", a = cp$a, b = cp$b)
  ip_type <- params$informative_prior %||% "pooled_beta"
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  map_info <- NULL
  if (identical(ip_type, "pooled_beta")) {
    if_prior <- RBesT::mixbeta(c(1, cp$a + sum(hc$x), cp$b + sum(hc$n - hc$x)))
    if_desc <- sprintf("pooled historical Beta(%g, %g)", cp$a + sum(hc$x), cp$b + sum(hc$n - hc$x))
  } else if (identical(ip_type, "map")) {
    fm <- fit_map_mixture(hc, map_with_defaults(params, tau_scale = 0.5, n_components = 3L), execution)   # SAM keeps the MAP defaults before RMAP 1.3 / 1.4
    if_prior <- fm$map_mix; map_info <- list(max_rhat = fm$max_rhat, n_components = ncol(fm$map_mix))
    if_desc <- sprintf("MAP prior (%d components) from %d studies", ncol(fm$map_mix), hc$H)
  } else stop("informative_prior must be 'pooled_beta' or 'map'")
  theta_h <- params$theta_h %||% sum(if_prior[1, ] * if_prior[2, ] / (if_prior[2, ] + if_prior[3, ]))  # mixture mean; same value as summary(if_prior)["mean"]
  odds <- params$prior_odds %||% 1
  if (!is.numeric(odds) || length(odds) != 1 || !is.finite(odds) || odds <= 0) stop("prior_odds must be a positive number")
  method_w <- params$method_w %||% if (odds == 1) "LRT" else "PPR"
  if (identical(method_w, "LRT") && odds != 1) stop("prior_odds needs SAMprior's PPR weight (method_w = 'PPR'); the LRT weight ignores it")
  w <- suppressMessages(SAMprior::SAM_weight(if.prior = if_prior, theta.h = theta_h, method.w = method_w,
                                             prior.odds = odds, delta = delta, n = nc, r = xc))
  w <- unname(as.numeric(w))
  nf_prior <- RBesT::mixbeta(c(1, nf$a, nf$b))
  prior <- suppressMessages(SAMprior::SAM_prior(if.prior = if_prior, nf.prior = nf_prior, weight = w))
  post <- RBesT::postmix(prior, r = xc, n = nc)
  out <- assemble_from_control_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  # LRT statistic for the record (same formula as SAMprior::SAM_weight.betaMix)
  R <- max(dbinom(xc, nc, min(theta_h + delta, 0.99)), dbinom(xc, nc, max(theta_h - delta, 0.01))) / dbinom(xc, nc, theta_h)
  out$borrowing <- list(
    prior_ess = ess_all(prior),
    weight = list(value = w, definition = "sam_data_dependent_weight",
                  note = sprintf("w = 1/(1+R%s), R = %.4g from the %s with theta_h = %.4g and delta = %g; this weight depends on the current data",
                                 if (odds == 1) "" else sprintf(" / %g", odds), R, method_w, theta_h, delta)),
    conflict_diagnostics = c(list(likelihood_ratio_R = R, theta_h = theta_h, delta = delta, method = method_w, prior_odds = odds,
                                  informative_prior = if_desc, nf_prior = sprintf("Beta(%g, %g)", nf$a, nf$b),
                                  posterior_informative_weight = 1 - unname(post[1, ncol(post)])), map_info),
    prior_description = sprintf("SAM prior: %s mixed with Beta(%g, %g), data-dependent weight %.4g", if_desc, nf$a, nf$b, w),
    control_prior_mixture = mixture_components(prior, "informative", "vague", 1))
  out$warnings <- character()
  out$engine <- engine_meta("SAMprior", "SAMprior", "SAM_weight/SAM_prior + RBesT::postmix")
  out
}
