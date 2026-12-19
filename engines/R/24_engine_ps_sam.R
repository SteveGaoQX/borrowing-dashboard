# PS-integrated self-adapting mixture prior (PS-SAM; Zhao, Yang, Laird, Chen & Yuan 2025) via SAMprior, the authors'
# package: PS_prior.beta / PS_prior.norm (ps.method = "Weighting") -> SAM_weight (LRT, or PPR with prior_odds) -> SAM_prior -> RBesT::postmix.
# Participant-level records with covariates are required, as for PSCL; binary and continuous outcomes share the code.
# The PS step follows the setup Steve and Lang Lang ran on Rockfish (RWD_lang exp 26/27, R/experiment/26/parallel_comparison.R,
# block "PS_SAM", lines 118-152; copy in codebase/own_projects/RWD_lang), whose trim is also SAMprior's default; from
# PS_SAM 1.2 the informative and vague priors and delta follow the paper and SAMprior instead of RWD_lang.
# codebase/methods/B4_ps_sam/HYPERPARAMS.md gives each default with its source:
#  - PS model: logistic regression (MatchIt distance "glm") of current-control membership G on every listed covariate,
#    main effects, fitted on the current controls (G = 1) and all external controls (G = 0); the current treated rows are
#    left out and every row gets treat = 0, as RWD_lang's data_hybrid. Several historical studies form one external group.
#  - trim = [0.1, 0.9] on the PS: external controls outside are dropped; the rest get ATT odds weights e / (1 - e), which
#    PS_prior rescales to sum to Kish's n* = (sum w)^2 / sum w^2.
#  - informative prior (PS_SAM 1.2): binary Beta(1 + sum w*y, 1 + n* - sum w*y), the paper's initial Beta(a, b) with
#    a = b = 1 (Zhao et al. 2025, section 2.2.2) added to PS_prior.beta's result, which has none; so retained external
#    controls that are all responders or all non-responders still give a proper prior. Continuous N(ybar*, s*^2 / n*).
#  - SAM: LRT weight on the current-control records at theta_h = the mean of the informative prior; delta is required on
#    both endpoints (the paper and SAMprior give no default). The vague component: binary the plan's control_vague_prior
#    (Beta(1, 1) in example plans, also SAMprior's default); continuous SAMprior's own default (PS_SAM 1.2), the
#    unit-information N(theta_h, s*^2), so a SAM weight of 0 leaves about one external patient's worth in the prior and
#    is not exactly NO_BORROW. nf_prior overrides either.
# The engine recomputes the PS prior with glm / trimming / Kish for the diagnostics and warns if PS_prior disagrees.

PS_SAM_THRESHOLDS <- list(abs_smd = 0.1, trimmed_fraction = 0.2)

engine_ps_sam <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("SAMprior"); need_package("RBesT"); need_package("MatchIt")
  df <- read_participant_level(dataset)
  iss <- pl_issues(dataset, df)
  if (length(iss)) stop(paste(iss, collapse = "; "))
  af <- pl_analysis_frame(dataset, df)
  cont <- is_continuous(dataset)
  trim <- as.numeric(unlist(params$trim %||% c(0.1, 0.9)))
  if (length(trim) != 2 || any(!is.finite(trim)) || trim[1] < 0 || trim[2] > 1 || trim[1] >= trim[2])
    stop("trim must be two numbers 0 <= lower < upper <= 1")
  # PS_prior's input as in RWD_lang: current controls (G = 1) and every external control (G = 0), treat A = 0 for all
  fr <- af$frame[af$frame$arm == "control", , drop = FALSE]
  d <- data.frame(G = fr$grp, A = 0L, Y = fr$y, fr[af$covariates])
  fml <- paste("G ~", paste(af$covariates, collapse = " + "))
  cc <- d$G == 1; ex <- d$G == 0
  if (!any(ex)) stop("PS_SAM requires participant-level records of external controls")
  yc <- d$Y[cc]; n <- length(yc)
  # independent recomputation of PS_prior (base-R glm, trimming, odds weights, Kish ESS); also guards the cases where
  # PS_prior would return an undefined or improper prior instead of failing
  ps <- unname(stats::glm(stats::as.formula(fml), family = stats::binomial(), data = d)$fitted.values)
  kept <- ex & ps >= trim[1] & ps <= trim[2]
  if (!any(kept))
    stop(sprintf("no external control has a propensity score inside trim [%g, %g] (external PS %.3g to %.3g): no informative prior can be formed; widen trim or check the overlap",
                 trim[1], trim[2], min(ps[ex]), max(ps[ex])))
  wr <- ps[kept] / (1 - ps[kept])
  nstar <- sum(wr)^2 / sum(wr^2)
  wc <- wr / sum(wr) * nstar
  yk <- d$Y[kept]
  if (cont) {
    if (nstar <= 1) stop(sprintf("the %d retained external control(s) have Kish effective sample size %.4g; PS_prior.norm's weighted variance needs more than 1", sum(kept), nstar))
    m_star <- sum(wc * yk) / sum(wc)
    v_star <- sum(wc * (yk - m_star)^2) / (nstar - 1)
    if (!(v_star > 0)) stop("the retained external controls all have the same outcome: the PS-weighted variance is 0")
    recomputed <- c(m_star, sqrt(v_star / nstar))
  } else {
    recomputed <- c(sum(wc * yk), nstar - sum(wc * yk))   # PS_prior.beta's Beta, before the paper's initial Beta(1, 1)
  }
  set.seed(execution$seed)
  ps_fun <- if (cont) SAMprior::PS_prior.norm else SAMprior::PS_prior.beta
  # retained external controls all responders or all non-responders: PS_prior.beta would build Beta(sum w*y, n* - sum w*y)
  # with a zero shape, which rounding can make slightly negative (RBesT then refuses it); the engine takes its own
  # recomputation, the same numbers, and the paper's Beta(1, 1) is added below
  degenerate <- !cont && (all(yk == 0) || all(yk == 1))
  if_prior <- if (degenerate) RBesT::mixbeta(c(1, pmax(recomputed, 0))) else withCallingHandlers(   # engine's own glm / Kish
    suppressMessages(ps_fun(formula = fml, data = d, outcome = "Y", study = "G", treat = "A", distance = "glm",
                            ps.method = "Weighting", trim = trim)),
    # the Weighting branch runs MatchIt's default 1:1 nearest-neighbour matching only to obtain the PS; a matching
    # warning there says nothing about the weights
    warning = function(w) if (grepl("Fewer control units than treated units", gsub("\\s+", " ", conditionMessage(w)), fixed = TRUE)) invokeRestart("muffleWarning"))
  pkg <- unname(if_prior[2:3, 1])
  warns <- character()
  gap <- max(abs(pkg - recomputed) / pmax(1, abs(recomputed)))
  if (cont) gap <- max(gap, abs(RBesT::sigma(if_prior) - sqrt(v_star)) / max(1, sqrt(v_star)))
  if (!is.finite(gap) || gap > 1e-8)
    warns <- c(warns, sprintf("PS_prior's informative prior differs from the engine's glm / trimming / Kish recomputation by %.3g (relative); the PS diagnostics come from the recomputation", gap))
  if (!cont) {
    # the paper's initial Beta(a, b), a = b = 1, which PS_prior.beta leaves out
    pkg <- pkg + 1
    if_prior <- RBesT::mixbeta(c(1, pkg[1], pkg[2]))
  }
  # SAM step
  theta_h <- if (cont) pkg[1] else pkg[1] / sum(pkg)   # mean of the PS prior = SAMprior's default theta.h
  delta <- params$delta
  delta_source <- "plan"
  if (is.null(delta))
    stop(sprintf("PS_SAM requires params$delta, the clinically significant difference (%s); it has no default",
                 if (cont) "outcome units" else "response-rate scale"))
  delta <- as.numeric(delta)
  if (!is.finite(delta) || delta <= 0) stop("delta must be > 0")
  # prior odds p(H0: no conflict) / p(H1), as for SAM: SAMprior applies them only in its
  # PPR weight, w = 1 / (1 + R / prior_odds), which equals the LRT weight at odds 1, so odds 1 (the default) keeps method LRT
  odds <- params$prior_odds %||% 1
  if (!is.numeric(odds) || length(odds) != 1 || !is.finite(odds) || odds <= 0) stop("prior_odds must be a positive number")
  method_w <- if (odds == 1) "LRT" else "PPR"
  w <- unname(as.numeric(suppressMessages(SAMprior::SAM_weight(if.prior = if_prior, theta.h = theta_h, method.w = method_w, prior.odds = odds,
                                                               delta = delta, data = yc))))
  # LRT statistic for the record (SAMprior's formulas: SAM_weight.normMix in summary form, SAM_weight.betaMix)
  w_c <- 1 - w
  if (cont) {
    R <- sam_normal_lrt(theta_h, delta, mean(yc), n, stats::sd(yc))
  } else {
    # binary: always SAMprior's formula on the log scale. SAM_weight.betaMix divides ordinary binomial probabilities, which
    # underflow with a large current arm far from theta_h (all of them: NaN; some of them: a wrong weight, or exactly 1
    # where the vague component still matters after updating); the complement 1 - w is kept separately so a weight
    # near 1 does not round the vague component away
    bw <- ps_sam_binary_weight(theta_h, delta, sum(yc), n, odds)
    if (!is.finite(w) || abs(w - bw$w) > 1e-8 || (w == 1 && bw$w_c > 0) || (w == 0 && bw$w > 0))
      warns <- c(warns, sprintf("SAMprior's SAM_weight gave %s, which loses numerical precision here; the weight is the same formula on the log scale, w = %.12g with the vague component's weight 1 - w = %.3g computed separately",
                                format(w, digits = 12), bw$w, bw$w_c))
    R <- bw$R; w <- bw$w; w_c <- bw$w_c
  }
  nf_source <- if (!is.null(params$nf_prior)) "params nf_prior" else if (cont)
    "SAMprior's default unit-information prior N(theta_h, s*^2)" else "the plan's control_vague_prior"
  if (cont) {
    # SAM_prior.normMix's default nf.prior: mixnorm(c(1, mean of the informative prior, sigma(if.prior)))
    nf <- params$nf_prior %||% list(mean = unname(summary(if_prior)["mean"]), sd = RBesT::sigma(if_prior))
    nf_prior <- RBesT::mixnorm(vague = c(1, nf$mean, nf$sd), sigma = RBesT::sigma(if_prior))
    nf_desc <- sprintf("N(%.6g, %.6g^2)", nf$mean, nf$sd)
    if_desc <- sprintf("PS-weighted external N(%.6g, %.6g^2) (Kish n* = %.4g of %d retained external controls, weighted SD %.4g)",
                       pkg[1], pkg[2], nstar, sum(kept), RBesT::sigma(if_prior))
  } else {
    cp <- estimand$control_vague_prior
    nf <- params$nf_prior %||% list(dist = "beta", a = cp$a, b = cp$b)
    nf_prior <- RBesT::mixbeta(vague = c(1, nf$a, nf$b))
    nf_desc <- sprintf("Beta(%g, %g)", nf$a, nf$b)
    if_desc <- sprintf("PS-weighted external Beta(%.6g, %.6g) (initial Beta(1, 1) + Kish n* = %.4g of %d retained external controls)", pkg[1], pkg[2], nstar, sum(kept))
  }
  # SAM_prior.betaMix is mixcombine(if, nf, weight = c(w, 1 - w)); binary passes the separately computed complement
  prior <- if (cont) suppressMessages(SAMprior::SAM_prior(if.prior = if_prior, nf.prior = nf_prior, weight = w)) else
    RBesT::mixcombine(if_prior, nf_prior, weight = c(w, w_c))
  post <- RBesT::postmix(prior, data = yc)
  out <- (if (cont) assemble_from_control_normal_mixture else assemble_from_control_mixture)(
    post[1, ], post[2, ], post[3, ], dataset, estimand, execution, rules, basis_control = "mixture_exact")
  ess <- if (cont) lapply(ess_all_normal(prior, RBesT::sigma(if_prior)), function(e)
    c(e, list(note = sprintf("patients with the PS-weighted external SD %.4g (reference scale of the PS prior)", RBesT::sigma(if_prior))))) else
    # RBesT's ELIR integration can fail on a Beta component near the 0 or 1 boundary (e.g. Beta(1, 1 + n*) when every
    # retained external control is a non-responder) and returns a negative value with a warning: left out like an undefined one
    withCallingHandlers(ess_all(prior), warning = function(w) if (grepl("Negative ESS", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
  undefined <- !vapply(ess, function(e) isTRUE(is.finite(e$value) && e$value >= 0), logical(1))
  if (any(undefined))
    warns <- c(warns, sprintf("prior ESS (%s) not defined for this mixture and left out", paste(vapply(ess[undefined], `[[`, "", "definition"), collapse = ", ")))
  diag <- ps_sam_diagnostics(d, ps, kept, wr, nstar, trim, af, if_prior, cont)
  if (degenerate) diag$table$ps_model <- sub("SAMprior PS_prior, MatchIt [^ ]+ distance 'glm'", "base-R glm, the model SAMprior's PS_prior fits; PS_prior.beta is skipped when the retained external outcomes are all equal", diag$table$ps_model)
  out$borrowing <- list(
    prior_ess = ess[!undefined],
    weight = list(value = w, definition = "sam_data_dependent_weight",
                  note = sprintf("w = 1/(1+R%s), R = %.4g from SAMprior's LRT on the %d current-control records with theta_h = %.6g (mean of the PS-weighted prior) and delta = %.6g (%s); this weight depends on the current data",
                                 if (odds == 1) "" else sprintf(" / %g", odds), R, n, theta_h, delta, delta_source)),
    conflict_diagnostics = list(likelihood_ratio_R = R, theta_h = theta_h, delta = delta, delta_source = delta_source, method = method_w, prior_odds = odds,
                                informative_prior = if_desc, nf_prior = nf_desc, nf_prior_source = nf_source, kish_ess = nstar,
                                posterior_informative_weight = unname(post[1, 1])),
    ps_diagnostics = diag$table,
    prior_description = sprintf("PS-SAM prior: %s mixed with %s, data-dependent weight %.4g", if_desc, nf_desc, w),
    control_prior_mixture = (if (cont) normal_components else mixture_components)(prior, "ps_informative", "vague", 1))
  out$warnings <- c(warns, diag$flags)
  out$engine <- engine_meta("SAMprior", "SAMprior", if (cont)
    sprintf("PS_prior.norm(Weighting) -> SAM_weight(%s) -> SAM_prior + RBesT::postmix", method_w) else
    sprintf("%s -> SAMprior's %s weight on the log scale, with 1 - w computed separately -> RBesT::mixcombine(informative, vague, weight = c(w, 1 - w)) -> RBesT::postmix",
            if (degenerate) "engine glm / trimming / Kish (PS_prior.beta skipped: retained external outcomes all equal) + Beta(1, 1)" else "PS_prior.beta(Weighting) + Beta(1, 1)", method_w))
  out
}

# Diagnostics to read before a PS-SAM result: trimming, Kish ESS, standardized mean differences (before trimming, after
# trimming, after PS weighting) and a PS histogram with the trimming range. Computed from the engine's recomputation.
# SAMprior's binary LRT weight (SAM_weight.betaMix: theta_h +/- delta clipped to [0.01, 0.99], w = 1 / (1 + R / odds)) on
# the log scale, with the complement 1 - w computed directly
ps_sam_binary_weight <- function(theta_h, delta, x, n, odds = 1) {
  lp <- function(p) stats::dbinom(x, n, p, log = TRUE)
  log_r <- max(lp(min(theta_h + delta, 0.99)), lp(max(theta_h - delta, 0.01))) - lp(theta_h)
  list(w = stats::plogis(log(odds) - log_r), w_c = stats::plogis(log_r - log(odds)), R = exp(log_r), log_R = log_r)
}

ps_sam_diagnostics <- function(d, ps, kept, wr, nstar, trim, af, if_prior, continuous) {
  cc <- d$G == 1; ex <- d$G == 0
  thr <- PS_SAM_THRESHOLDS
  smd <- lapply(af$covariates, function(v) {
    x <- d[[v]]
    s <- sqrt((stats::var(x[cc]) + stats::var(x[ex])) / 2)
    if (!is.finite(s) || s == 0) s <- NA_real_
    list(covariate = unname(af$labels[v]),
         before = (mean(x[ex]) - mean(x[cc])) / s,
         after_trimming = (mean(x[kept]) - mean(x[cc])) / s,
         after_weighting = (sum(wr * x[kept]) / sum(wr) - mean(x[cc])) / s)
  })
  rng <- range(ps)
  if (diff(rng) < 1e-9) rng <- rng + c(-0.005, 0.005)
  br <- seq(rng[1], rng[2], length.out = 26)
  h <- function(m) as.integer(graphics::hist(ps[m], breaks = br, plot = FALSE, include.lowest = TRUE)$counts)
  n_ext <- sum(ex); n_kept <- sum(kept); n_trim <- n_ext - n_kept
  flags <- character()
  if (n_trim > 0) flags <- c(flags, sprintf("%d of %d external controls trimmed (propensity score outside [%g, %g]); the informative prior uses the other %d", n_trim, n_ext, trim[1], trim[2], n_kept))
  if (n_trim / n_ext > thr$trimmed_fraction) flags <- c(flags, sprintf("poor overlap: %.0f%% of external controls trimmed (heuristic threshold %.0f%%)", 100 * n_trim / n_ext, 100 * thr$trimmed_fraction))
  bad <- Filter(function(r) is.finite(r$after_weighting) && abs(r$after_weighting) > thr$abs_smd, smd)
  if (length(bad)) flags <- c(flags, sprintf("residual imbalance after PS weighting: %s (|SMD| > %.1f)", paste(vapply(bad, function(r) sprintf("%s %.2f", r$covariate, r$after_weighting), ""), collapse = ", "), thr$abs_smd))
  pkg <- unname(if_prior[2:3, 1])
  list(flags = flags, table = list(
    ps_model = sprintf("logistic regression of current-control membership on %s, main effects (SAMprior PS_prior, MatchIt %s distance 'glm'), fitted on %d current controls and %d external controls; current treated rows left out",
                       paste(unname(af$labels), collapse = ", "), as.character(utils::packageVersion("MatchIt")), sum(cc), n_ext),
    trimming = list(range = trim, n_external = n_ext, n_trimmed = n_trim, n_retained = n_kept,
                    n_trimmed_below = sum(ex & ps < trim[1]), n_trimmed_above = sum(ex & ps > trim[2]),
                    n_current_control_outside = sum(cc & (ps < trim[1] | ps > trim[2])),
                    note = "Only external controls are trimmed; every current control stays in the analysis (SAMprior PS_prior)"),
    weighting = list(definition = "ATT odds weights e / (1 - e) of the retained external controls, rescaled to sum to Kish's effective sample size n* = (sum w)^2 / sum w^2 (SAMprior PS_prior, ps.method = Weighting)",
                     kish_ess = nstar, n_retained = n_kept, max_rescaled_weight = max(wr) / sum(wr) * nstar, weight_ratio_max_min = max(wr) / min(wr)),
    informative_prior = if (continuous) list(dist = "normal", mean = pkg[1], sd = pkg[2], sigma = RBesT::sigma(if_prior),
                                             note = "N(ybar*, s*^2 / n*): PS-weighted mean and variance (divisor n* - 1) of the retained external controls; sigma = s*") else
      list(dist = "beta", a = pkg[1], b = pkg[2], note = "Beta(1 + sum w*y, 1 + n* - sum w*y) with the rescaled weights w*: the paper's initial Beta(1, 1), which SAMprior's PS_prior.beta leaves out, plus the PS-weighted external controls"),
    smd = list(definition = "(external mean - current-control mean) / sqrt((var_current_control + var_external) / 2), denominator from untrimmed data; after_weighting uses the PS-weighted mean of the retained external controls",
               rows = smd),
    ps_histogram = list(breaks = br, current_control = h(cc), external_retained = h(kept), external_trimmed = h(ex & !kept), trim = trim),
    thresholds = thr))
}
