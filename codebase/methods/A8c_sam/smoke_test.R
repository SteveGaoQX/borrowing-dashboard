source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A8c SAM prior — smoke test of SAMprior (SAM_weight -> SAM_prior -> RBesT::postmix) on a tiny binary example.
# Same call chain as the platform engine engines/R/15_engine_sam.R (informative_prior = pooled_beta).
# Data: historical controls 20/80, current control 13/30, treatment 18/30. delta = 0.15 (SAMprior man-page example value).
row <- "A8c"; chosen <- "SAMprior"; pkg <- "SAMprior"
res <- tryCatch({
  suppressPackageStartupMessages({ library(RBesT); library(SAMprior) })
  set.seed(20261019)  # nothing below draws random numbers; set for uniformity
  xh <- 20; nh <- 80; xc <- 13; nc <- 30; xt <- 18; nt <- 30; delta <- 0.15
  if_prior <- mixbeta(inf = c(1, 1 + xh, 1 + nh - xh))     # pooled historical posterior from Beta(1,1): Beta(21, 61)
  nf_prior <- mixbeta(nf = c(1, 1, 1))                      # vague component Beta(1,1)
  theta_h <- unname(summary(if_prior)["mean"])              # = 21/82, the package default theta.h
  w <- suppressMessages(SAM_weight(if.prior = if_prior, theta.h = theta_h, method.w = "LRT", prior.odds = 1,
                                   delta = delta, n = nc, r = xc))
  w <- unname(as.numeric(w))
  prior <- suppressMessages(SAM_prior(if.prior = if_prior, nf.prior = nf_prior, weight = w))
  post_c <- postmix(prior, r = xc, n = nc)
  post_t <- postmix(mixbeta(c(1, 1, 1)), r = xt, n = nt)    # treatment arm: Beta(1,1), never borrowed
  # closed-form checks: (1) the paper's LRT weight (Yang et al. 2023 eq. 3, w = R/(1+R) with R = L(theta_h)/max L(theta_h +- delta));
  # (2) the conjugate mixture update of the SAM prior
  R_paper <- dbinom(xc, nc, theta_h) / max(dbinom(xc, nc, theta_h + delta), dbinom(xc, nc, theta_h - delta))
  w_paper <- R_paper / (1 + R_paper)
  lw <- log(prior[1, ]) + lbeta(prior[2, ] + xc, prior[3, ] + nc - xc) - lbeta(prior[2, ], prior[3, ])
  pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  mean_cf <- sum(pw * (prior[2, ] + xc) / (prior[2, ] + prior[3, ] + nc))
  s_post <- summary(post_c)
  stopifnot(abs(w - w_paper) < 1e-10, abs(unname(s_post[["mean"]]) - mean_cf) < 1e-10)
  p_sup <- pmixdiff(post_t, post_c, 0, lower.tail = FALSE)  # P(p_t - p_c > 0 | data)
  list(status = "ok",
       summary = sprintf("SAM_weight (LRT) w = %.4f equals the paper's formula; SAM prior posterior p_c mean %.4f equals the conjugate update; P(p_t > p_c) = %.4f",
                         w, s_post[["mean"]], p_sup),
       numbers = list(theta_h = theta_h, lrt_R_paper = R_paper, sam_weight = w, sam_weight_paper_formula = w_paper,
                      prior_ess_elir = unname(ess(prior, method = "elir")),
                      informative_ess = unname(ess(if_prior, method = "elir")),
                      posterior_informative_weight = unname(post_c[1, 1]), posterior_informative_weight_closed_form = pw[1],
                      p_c_post_mean = unname(s_post[["mean"]]), p_c_post_mean_closed_form = mean_cf,
                      p_c_post_sd = unname(s_post[["sd"]]),
                      p_c_q025 = unname(qmix(post_c, 0.025)), p_c_q975 = unname(qmix(post_c, 0.975)),
                      p_superiority = unname(p_sup),
                      rbest_version = as.character(packageVersion("RBesT")),
                      settings = "if.prior Beta(21,61) (pooled 20/80 on Beta(1,1)), nf.prior Beta(1,1), method.w LRT, prior.odds 1, delta 0.15, theta.h = mean(if.prior); treatment Beta(1,1); seed 20261019 (no RNG used)"))
}, error = function(e) list(status = "failed", summary = "SAMprior smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
