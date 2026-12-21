# Empirical Bayes robust MAP prior (EB-rMAP; Zhang, Shen, Li, Ye & Chiang 2023, Pharmaceutical Statistics 22:846).
# The robust MAP prior f_w = (1 - w) MAP + w vague, with the vague weight chosen from the current control data:
# w_EB = the smallest w on 0, 0.01, ..., 1 whose prior predictive p-value of the observed control result is at least
# gamma (w_EB = 1 if none is). The weight comes from the authors' package EBrmap 1.0 (github squallteo/EBrmap, commit
# 1092266, snapshot in codebase/packages/EBrmap): its R files are loaded from the snapshot, not installed (below).
# The MAP part is the robust MAP engine's (14_engine_rmap.R / 22_engines_continuous.R): gMAP + automixfit for two or
# more historical studies, the study itself for one (Steve 2026-12-20). The vague part and the update are the authors':
# binary vague Beta(1, 1); continuous vague N(robust_mean, sigma^2 / robust_n) with the data SD sigma (the vignette's
# mixnorm(c(1, m, 1), sigma = sigma, param = "mn")); then RBesT postmix with the current control. Treatment is not borrowed.

# EBrmap's NAMESPACE imports nothing, although its two functions use magrittr's pipe and dplyr / tibble verbs unqualified
# (its vignettes attach tidyverse). Loading the files into an environment that binds those few functions runs the authors'
# code as written without attaching anything. EB_rMAP() also tells binomial from normal by class(map_obj)[3], which is
# only right for an RBesT automixfit result (class c("EM", "EMbmm", "betaMix", "mix")); eb_rmap_classed() gives a mixture
# built directly (one historical study) that class vector.
eb_rmap_env <- local({
  env <- NULL
  function() {
    if (!is.null(env)) return(env)
    for (p in c("RBesT", "dplyr", "tibble", "magrittr", "assertthat")) need_package(p)
    src <- normalizePath(file.path(engines_root(), "..", "codebase", "packages", "EBrmap", "R"), mustWork = FALSE)
    files <- file.path(src, c("EB_rMAP.R", "wEB.R"))
    if (!all(file.exists(files))) stop(sprintf("EB-rMAP needs the authors' EBrmap code in %s (codebase/packages/EBrmap)", src), call. = FALSE)
    e <- new.env(parent = globalenv())
    assign("%>%", getExportedValue("magrittr", "%>%"), envir = e)
    assign("tibble", getExportedValue("tibble", "tibble"), envir = e)
    for (f in c("mutate", "filter", "select")) assign(f, getExportedValue("dplyr", f), envir = e)
    for (f in files) sys.source(f, envir = e)
    env <<- e
    e
  }
})

eb_rmap_classed <- function(mix, kind) {
  cls <- if (kind == "beta") c("EM", "EMbmm", "betaMix", "mix") else c("EM", "EMnmm", "normMix", "mix")
  class(mix) <- unique(c(cls, class(mix)))
  mix
}

eb_rmap_gamma <- function(params, default) {
  g <- params$gamma %||% default
  if (!is.numeric(g) || length(g) != 1 || !is.finite(g) || g <= 0 || g >= 1) stop("EB-rMAP gamma (the ppp cutoff) must lie in (0, 1)", call. = FALSE)
  g
}

# Binary: the authors' EB_rMAP loop body (codebase/packages/EBrmap/R/EB_rMAP.R) for the observed count only. EB_rMAP
# itself evaluates every count 0..n, and RBesT's pmix sums the predictive from 0 up to each count, which is quadratic in
# the control sample size; the weight at the observed count is the same (test-eb-rmap.R checks every count against
# EB_rMAP). w_EB = the smallest w on 0, 0.01, ..., 1 with ppp >= gamma, else 1 (ppp NA). Memoised for the R process, so a
# fixed-history simulation evaluates each distinct count once per configuration (at most 500 kept).
eb_rmap_weights <- new.env(parent = emptyenv())
eb_rmap_weights$entries <- list()
eb_rmap_weight_binary <- function(map_mix, vague, gamma, n, y) {
  key <- list(unclass(map_mix), unclass(vague), gamma, n, y)
  for (e in eb_rmap_weights$entries) if (identical(e$key, key)) return(e$value)
  a <- c(vague)[2]; b <- c(vague)[3]
  w <- seq(0, 1, 0.01)
  ppp <- vapply(w, function(wi) {
    rmap <- suppressMessages(RBesT::robustify(map_mix, weight = wi, mean = a / (a + b), n = a + b - 1))
    p_lower <- RBesT::pmix(RBesT::preddist(rmap, n = n), y)
    if (p_lower < 0.5) 2 * p_lower else 2 * (1 - p_lower)
  }, numeric(1))
  pass <- which(ppp >= gamma)
  value <- if (length(pass)) list(w = w[pass[1]], ppp = ppp[pass[1]]) else list(w = 1, ppp = NA_real_)
  eb_rmap_weights$entries <- c(utils::tail(eb_rmap_weights$entries, 499), list(list(key = key, value = value)))
  value
}

eb_rmap_weight_row <- function(obj, y) {
  w <- eb_rmap_env()$wEB(obj, y)
  row <- obj$wdt[which.min(abs(obj$wdt$y - y)), ]
  list(w = as.numeric(w), ppp = suppressWarnings(as.numeric(row$ppp_eb)))
}

eb_rmap_borrowing <- function(w, ppp, gamma, post, K, prior_description, extra = list()) {
  post_inf_w <- if (w > 0) 1 - unname(post[1, K]) else 1
  list(
    weight = list(value = 1 - w, definition = "eb_rmap_informative_weight",
                  note = sprintf("1 - w_EB: the weight left on the MAP part after the vague weight w_EB = %g was chosen from the current control data (smallest w on 0, 0.01, ..., 1 with ppp >= gamma = %g; EBrmap EB_rMAP)%s; posterior informative weight %.4g (in conflict_diagnostics)",
                                 w, gamma, if (is.na(ppp)) ", none reached gamma so w_EB = 1" else sprintf(", ppp %.4g", ppp), post_inf_w)),
    conflict_diagnostics = c(list(w_eb = w, ppp = ppp, gamma = gamma, gamma_reached = !is.na(ppp),
                                  posterior_informative_weight = post_inf_w, posterior_informative_weight_definition = "rmap_posterior_informative_weight"), extra),
    prior_description = prior_description)
}

engine_eb_rmap <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_eb_rmap_normal(dataset, params, estimand, execution, rules))
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("EB-rMAP requires at least one historical study")
  gamma <- eb_rmap_gamma(params, 0.80)   # the paper's binary value (Table 3), Steve 2026-12-20
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  single <- hc$H == 1
  fm <- if (single) rmap_single_study_binary(hc) else fit_map_mixture(hc, params, execution)   # 14_engine_rmap.R
  map_mix <- fm$map_mix
  vague <- RBesT::mixbeta(c(1, 1, 1))     # the paper's vague Beta(1, 1); EB_rMAP robustifies with mean a/(a+b), n = a+b-1
  wr <- eb_rmap_weight_binary(map_mix, vague, gamma, nc, xc)
  w <- wr$w
  # w_EB = 1 keeps the vague part only: the same prior as robustify(weight = 1), without MAP components of weight 0
  prior <- if (w >= 1) vague else if (w > 0) RBesT::robustify(map_mix, weight = w, mean = 0.5, n = 1) else map_mix
  post <- RBesT::postmix(prior, r = xc, n = nc)
  K <- ncol(post)
  out <- assemble_from_control_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  tau_sum <- tryCatch(as.list(fm$summary$tau[1, ]), error = function(e) NULL)
  desc <- paste0(
    if (single) sprintf("one historical study used directly as the MAP part, Beta(1 + %g, 1 + %g - %g) (not a MAP prior)", hc$x, hc$n, hc$x)
    else sprintf("MAP prior from %d historical studies (logit-normal random effects, tau ~ %s(%g)), %d-component Beta mixture",
                 hc$H, fm$tau_prior$dist %||% "HalfNormal", fm$tau_prior$scale, ncol(map_mix)),
    sprintf(", vague part Beta(1, 1) with weight w_EB = %g chosen from the current control (%g/%g events) at gamma = %g", w, xc, nc, gamma))
  b <- eb_rmap_borrowing(w, wr$ppp, gamma, post, K, desc,
                         c(list(tau_posterior = tau_sum, tau_prior = fm$tau_prior, n_mixture_components_map = ncol(map_mix)),
                           if (!single) list(max_rhat = fm$max_rhat), list(map_ess = ess_all(map_mix))))   # one study: no MCMC
  out$borrowing <- c(list(prior_ess = ess_all(prior)), b,
                     list(control_prior_mixture = mixture_components(prior, "map", "robust", if (w > 0) 1 else 0)))
  out$warnings <- eb_rmap_warnings(hc$H, wr$ppp, fm$max_rhat)
  out$engine <- engine_meta("EBrmap", "RBesT", paste0("eb_rmap_weight_binary (the authors' EB_rMAP loop body at the observed count; reference: EBrmap 1.0 EB_rMAP, codebase/packages/EBrmap, commit 1092266) + ",
                                                    if (single) "mixbeta/robustify/postmix (one historical study used directly, no chain-based fit)" else "gMAP/automixfit/robustify/postmix"))
  out
}

eb_rmap_warnings <- function(H, ppp, max_rhat, vague_note = NULL) {
  w <- character()
  if (H == 1) w <- c(w, "one historical study: used directly as the MAP part (the study's own posterior), not a MAP prior")
  if (H == 2) w <- c(w, "only 2 historical studies: between-study heterogeneity tau is driven by its prior")
  if (is.na(ppp)) w <- c(w, if (is.null(vague_note)) "no vague weight on 0, 0.01, ..., 1 reached the ppp cutoff gamma: w_EB = 1, the vague part Beta(1, 1) only (no borrowing)"
                            else paste0("no vague weight on 0, 0.01, ..., 1 reached the ppp cutoff gamma: w_EB = 1, the MAP part gets weight 0; ", vague_note))
  if (is.finite(max_rhat) && max_rhat > 1.05) w <- c(w, sprintf("gMAP max Rhat = %.3f (> 1.05): MCMC may not have converged", max_rhat))
  w
}

# Continuous: the predictive of the control mean uses the data SD sigma (the authors' package and vignette; Steve
# 2026-12-20), sigma known: by default the current control's sample SD, or a number the analyst gives (params$sigma).
# The MAP part is fitted as the robust MAP engine fits it (reference scale sigma_h); its reference scale is then set to
# sigma, as the vignette does (sigma(map_hat) <- sigma), so that EB_rMAP's preddist(n = n_C, sigma = sigma) is the
# predictive of the observed control mean. The weight is EB_rMAP evaluated at the observed mean itself (y_range of one
# point) rather than at the nearest point of a 100-point grid, which is what wEB would otherwise return.
engine_eb_rmap_normal <- function(dataset, params, estimand, execution, rules = list()) {
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("EB-rMAP requires at least one historical study")
  gamma <- eb_rmap_gamma(params, 0.85)   # the paper's continuous value (Section 4, Crohn's example)
  cc <- arm_normal(dataset$current$control)
  sig <- params$sigma %||% "current_control_sd"
  sigma <- if (identical(sig, "current_control_sd")) cc$sd else sig
  if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || sigma <= 0) stop("EB-rMAP sigma must be \"current_control_sd\" or a positive number", call. = FALSE)
  n_rob <- params$robust_n %||% 1
  if (!is.numeric(n_rob) || n_rob <= 0) stop("robust_n must be > 0")
  single <- hn$H == 1
  if (!single && is.null(params$beta_prior$mean))
    stop("EB-rMAP on a continuous endpoint with two or more historical studies needs the centre of the prior on the MAP intercept: set beta_prior$mean to \"historical_mean\" (the pooled mean of all historical patients) or to a number in outcome units", call. = FALSE)
  if (!single && is.null(params$beta_prior$sd)) params$beta_prior$sd <- "unit_information"
  fm <- if (single) rmap_single_study_normal(hn) else fit_map_mixture_normal(hn, params, execution)   # 22_engines_continuous.R
  map_mix <- fm$map_mix
  RBesT::sigma(map_mix) <- sigma
  m_rob <- params$robust_mean %||% unname(summary(map_mix)["mean"])
  vague <- RBesT::mixnorm(c(1, m_rob, sigma / sqrt(n_rob)), sigma = sigma)   # EB_rMAP robustifies with mean = m, n = 1, sigma = its SD
  obj <- suppressMessages(eb_rmap_env()$EB_rMAP(eb_rmap_classed(map_mix, "norm"), vague, ppp_cut = gamma, n = cc$n,
                                                 y_range = c(cc$mean, cc$mean), nbreak = 1))
  wr <- eb_rmap_weight_row(obj, cc$mean)
  w <- wr$w
  prior <- if (w >= 1) vague else if (w > 0) suppressMessages(RBesT::robustify(map_mix, weight = w, mean = m_rob, n = 1, sigma = sigma / sqrt(n_rob))) else map_mix
  post <- suppressMessages(RBesT::postmix(prior, m = cc$mean, se = sigma / sqrt(cc$n)))
  K <- ncol(post)
  out <- assemble_from_control_normal_mixture(post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  bp_req <- if (single) NULL else resolve_beta_prior_normal(params$beta_prior, hn, fm$sigma_h)
  tau_sum <- tryCatch(as.list(fm$summary$tau[1, ]), error = function(e) NULL)
  sig_txt <- if (identical(sig, "current_control_sd")) sprintf("sigma = %.4g, the current control's sample SD", sigma) else sprintf("sigma = %.4g, set by the analyst", sigma)
  desc <- paste0(
    if (single) sprintf("one historical study used directly as the MAP part, N(%.6g, %.6g^2) (its mean and SE; not a MAP prior)", hn$mean, hn$se)
    else sprintf("MAP prior from %d historical studies (normal random effects on the mean, tau ~ %s(%.4g), intercept ~ N(%.6g, %.4g^2)), %d-component normal mixture",
                 hn$H, fm$tau_prior$dist, fm$tau_prior$scale, bp_req$mean, bp_req$sd, ncol(map_mix)),
    sprintf(", vague part N(%.6g, %.6g^2) with weight w_EB = %g chosen from the current control mean %.6g (n = %g) at gamma = %g; %s (known), used in the predictive of the control mean and in the update",
            m_rob, sigma / sqrt(n_rob), w, cc$mean, cc$n, gamma, sig_txt))
  b <- eb_rmap_borrowing(w, wr$ppp, gamma, post, K, desc,
                         c(list(sigma = sigma, sigma_source = if (identical(sig, "current_control_sd")) "current_control_sd" else "analyst",
                                tau_posterior = tau_sum, tau_prior = fm$tau_prior, beta_prior = bp_req, sigma_historical = fm$sigma_h,
                                n_mixture_components_map = ncol(map_mix), map_ess = ess_all_normal(map_mix, sigma)),
                           if (!single) list(max_rhat = fm$max_rhat)))   # one study: no MCMC, no R-hat field
  out$borrowing <- c(list(prior_ess = lapply(ess_all_normal(prior, sigma), function(e) c(e, list(note = sprintf("patients with SD sigma = %.4g", sigma))))), b,
                     list(control_prior_mixture = normal_components(prior, "map", "robust", if (w > 0) 1 else 0)))
  out$warnings <- eb_rmap_warnings(hn$H, wr$ppp, fm$max_rhat,
                                   vague_note = sprintf("the vague part N(%.6g, %.6g^2) remains, worth robust_n = %g patient%s and centred on %s",
                                                        m_rob, sigma / sqrt(n_rob), n_rob, if (n_rob == 1) "" else "s",
                                                        if (is.null(params$robust_mean)) "the historical MAP mean, so the historical data still shape the prior through its centre"
                                                        else "robust_mean as set in the plan"))
  out$engine <- engine_meta("EBrmap", "RBesT", paste0("EBrmap 1.0 EB_rMAP/wEB (codebase/packages/EBrmap, commit 1092266) + ",
                                                    if (single) "mixnorm/robustify/postmix (one historical study used directly, no chain-based fit)" else "gMAP(gaussian)/automixfit/robustify/postmix"))
  out
}
