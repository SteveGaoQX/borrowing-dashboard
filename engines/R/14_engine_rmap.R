# Meta-analytic-predictive prior (RBesT): gMAP -> automixfit -> (robustify) -> postmix.

fit_map_mixture <- function(hc, params, execution) {
  need_package("RBesT"); need_package("rstan")
  tau <- params$tau_prior %||% list(dist = "HalfNormal", scale = 0.5)
  Nc <- as.integer(params$n_components %||% 3)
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

engine_rmap_rbest <- function(dataset, params, estimand, execution, rules = list()) {
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("RMAP requires at least one historical study")
  w_rob <- params$robust_weight %||% 0.2
  cp <- estimand$control_vague_prior
  rp <- params$robust_prior %||% list(dist = "beta", a = cp$a, b = cp$b)
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  fm <- fit_map_mixture(hc, params, execution)
  map_mix <- fm$map_mix
  prior <- if (w_rob > 0) RBesT::mixcombine(map_mix, RBesT::mixbeta(c(1, rp$a, rp$b)), weight = c(1 - w_rob, w_rob)) else map_mix
  post <- RBesT::postmix(prior, r = xc, n = nc)
  K <- ncol(post); n_rob <- if (w_rob > 0) 1 else 0
  out <- assemble_from_control_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  post_inf_w <- if (n_rob) 1 - unname(post[1, K]) else 1
  tau_sum <- tryCatch(as.list(fm$summary$tau[1, ]), error = function(e) NULL)
  out$borrowing <- list(
    prior_ess = ess_all(prior),
    weight = list(value = 1 - w_rob, definition = "rmap_prespecified_informative_weight",
                  note = sprintf("robust component Beta(%g, %g) with prespecified weight %g; posterior informative weight %.4g (reported separately in conflict_diagnostics)", rp$a, rp$b, w_rob, post_inf_w)),
    conflict_diagnostics = list(posterior_informative_weight = post_inf_w, posterior_informative_weight_definition = "rmap_posterior_informative_weight",
                                tau_posterior = tau_sum, tau_prior = fm$tau_prior, n_mixture_components_map = ncol(map_mix),
                                max_rhat = fm$max_rhat, map_ess = ess_all(map_mix)),
    prior_description = sprintf("MAP prior from %d historical studies (logit-normal random effects, tau ~ %s(%g)), %d-component Beta mixture%s",
                                hc$H, fm$tau_prior$dist %||% "HalfNormal", fm$tau_prior$scale, ncol(map_mix),
                                if (w_rob > 0) sprintf(", robustified with weight %g on Beta(%g, %g)", w_rob, rp$a, rp$b) else ""),
    control_prior_mixture = mixture_components(prior, "map", "robust", n_rob))
  warns <- character()
  if (hc$H < 3) warns <- c(warns, sprintf("only %d historical stud%s: between-study heterogeneity tau is driven by its prior", hc$H, if (hc$H == 1) "y" else "ies"))
  if (is.finite(fm$max_rhat) && fm$max_rhat > 1.05) warns <- c(warns, sprintf("gMAP max Rhat = %.3f (> 1.05): MCMC may not have converged", fm$max_rhat))
  out$warnings <- warns
  out$engine <- engine_meta("RBesT", "RBesT", "gMAP/automixfit/mixcombine/postmix")
  out
}
