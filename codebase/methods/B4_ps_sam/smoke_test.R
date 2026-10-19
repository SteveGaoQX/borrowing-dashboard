source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B4 PS-SAM smoke test (Zhao et al. 2025; SAMprior 3.0.0): PS_prior -> SAM_weight -> SAM_prior -> RBesT::postmix.
# Input: examples/datasets/synthetic_pscl_imbalanced_v1 (100 treated + 50 control current, 300 external controls,
# covariates x1..x4, binary outcome). PS_prior is given the CONTROL rows only (current + external), as in the package
# example, with study indicator G (1 = current) and treat indicator A (0 = control).
#  (1) ps.method = "Weighting" (default trim [0.1, 0.9]); the informative Beta prior is recomputed independently
#      (glm PS, trimming, odds weights e/(1-e), Kish ESS n* = (sum w)^2 / sum w^2, weights rescaled to sum n*),
#  (2) ps.method = "Matching" (nearest neighbour 1:1, caliper 0.2 hard-coded in the package; uses the RNG only for ties),
#  (3) SAM weight by the likelihood-ratio test with delta = 0.2 (README / binary vignette value), checked against
#      the closed form w = 1 / (1 + R); SAM prior = w * informative + (1 - w) * Beta(1, 1); conjugate posterior.
ROW <- "B4"; CHOSEN <- "SAMprior::PS_prior + SAM_weight + SAM_prior"
set.seed(20261019)
num <- list(); errs <- character(); parts <- c()
res <- tryCatch({
  suppressPackageStartupMessages({library(SAMprior); library(RBesT)})
  d <- utils::read.csv(file.path(SMOKE_ROOT, "examples", "datasets", "synthetic_pscl_imbalanced_v1.participants.csv"))
  d$G <- as.integer(d$source == "current"); d$A <- as.integer(d$arm == "treatment")
  dat <- d[d$A == 0, c("G", "A", "x1", "x2", "x3", "x4", "outcome")]
  fml <- "G ~ x1 + x2 + x3 + x4"
  yc <- d$outcome[d$G == 1 & d$A == 0]; yt <- d$outcome[d$G == 1 & d$A == 1]
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))

  ## (1) Weighting
  pw <- quiet(PS_prior(formula = fml, data = dat, outcome = "outcome", study = "G", treat = "A",
                       ps.method = "Weighting", trim = c(0.1, 0.9)))
  e <- stats::glm(stats::as.formula(fml), family = stats::binomial(), data = dat)$fitted.values
  keep <- dat$G == 0 & e >= 0.1 & e <= 0.9
  w <- e[keep] / (1 - e[keep]); nstar <- sum(w)^2 / sum(w^2); wc <- w / sum(w) * nstar; xstar <- sum(wc * dat$outcome[keep])
  ab <- unname(pw[2:3, 1])
  num$weighting_n_external <- sum(dat$G == 0); num$weighting_n_external_kept_after_trim <- sum(keep)
  num$weighting_kish_ess <- nstar; num$weighting_weighted_responders <- xstar
  num$weighting_informative_beta <- ab
  num$weighting_absdiff_vs_recomputed <- max(abs(ab - c(xstar, nstar - xstar)))
  if (num$weighting_absdiff_vs_recomputed > 1e-8) stop("PS_prior Weighting differs from the independent recomputation")

  ## (2) Matching
  pm <- quiet(PS_prior(formula = fml, data = dat, outcome = "outcome", study = "G", treat = "A",
                       ps.method = "Matching", method = "nearest", ratio = 1))
  num$matching_informative_beta <- unname(pm[2:3, 1]); num$matching_n_matched_external <- sum(pm[2:3, 1])

  ## (3) SAM weight, SAM prior, posterior (Weighting prior)
  delta <- 0.2
  wsam <- quiet(SAM_weight(if.prior = pw, delta = delta, data = yc))
  th <- ab[1] / sum(ab); n <- length(yc); r <- sum(yc)
  R <- max(stats::dbinom(r, n, min(th + delta, 0.99)), stats::dbinom(r, n, max(th - delta, 0.01))) / stats::dbinom(r, n, th)
  sam <- quiet(SAM_prior(if.prior = pw, nf.prior = mixbeta(c(1, 1, 1)), weight = wsam))
  post_c <- postmix(sam, n = n, r = r)
  post_t <- postmix(mixbeta(c(1, 1, 1)), n = length(yt), r = sum(yt))
  dc <- rmix(post_c, 20000); dt <- rmix(post_t, 20000)
  wsam_m <- quiet(SAM_weight(if.prior = pm, delta = delta, data = yc))
  num$current_control_n <- n; num$current_control_responders <- r
  num$sam_delta <- delta; num$sam_weight_lrt <- wsam; num$sam_weight_closed_form <- 1 / (1 + R)
  num$sam_weight_lrt_matching_prior <- wsam_m
  num$posterior_mean_p_control <- summary(post_c)[["mean"]]; num$posterior_sd_p_control <- summary(post_c)[["sd"]]
  num$no_borrow_mean_p_control <- (1 + r) / (2 + n)
  num$posterior_mean_risk_difference_mc <- mean(dt - dc); num$prob_rd_gt_0_mc <- mean(dt > dc)
  num$truth_p_control <- 0.3913093014691654
  if (abs(wsam - 1 / (1 + R)) > 1e-12) stop("SAM_weight differs from the closed-form LRT weight")
  "ok"
}, error = function(e) { errs <<- c(errs, conditionMessage(e)); "failed" })
status <- res
summary <- if (status == "ok") sprintf(paste0(
  "PS_prior Weighting: Beta(%.2f, %.2f) (Kish ESS %.1f of %d external; matches recomputation); Matching: Beta(%.0f, %.0f); ",
  "SAM LRT weight %.3f (delta 0.2, closed form match); posterior mean p_control %.4f (no borrowing %.4f)"),
  num$weighting_informative_beta[1], num$weighting_informative_beta[2], num$weighting_kish_ess, num$weighting_n_external,
  num$matching_informative_beta[1], num$matching_informative_beta[2], num$sam_weight_lrt,
  num$posterior_mean_p_control, num$no_borrow_mean_p_control) else "PS-SAM smoke test errored"
num$matchit_version <- tryCatch(as.character(packageVersion("MatchIt")), error = function(e) NA)
num$rbest_version <- tryCatch(as.character(packageVersion("RBesT")), error = function(e) NA)
smoke_write(ROW, CHOSEN, "SAMprior", status, summary, numbers = num, error = if (length(errs)) paste(errs, collapse = " | ") else NULL)
