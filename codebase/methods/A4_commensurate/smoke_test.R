source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A4 commensurate prior — smoke test of psBayesborrow::commensurate.bin (CRAN binary with precompiled Stan models).
# THIS IS THE psBayesborrow DEFINITION, NOT THE PLATFORM'S PRIMARY ENGINE:
#   gammaCC ~ N(gammaEC, tau), tau ~ HalfNormal(0, scale)  -> tau is a STANDARD DEVIATION (larger tau = LESS borrowing);
#   theta (log-OR), gammaCC, gammaEC have no prior statement in the Stan file (improper flat priors).
# The platform engine (engines/inst/stan/commensurate_logit.stan, psborrow2 formulation) puts a Gamma prior on a
# PRECISION tau and N(0, 10) priors on the log-odds; it cannot be run here (rstan compilation is not allowed on this Mac).
# All historical studies are pooled into one external-control cohort (psBayesborrow has no study index).
row <- "A4"; chosen <- "psBayesborrow::commensurate.bin (smoke only; platform primary = engines/inst/stan/commensurate_logit.stan)"; pkg <- "psBayesborrow"
res <- tryCatch({
  suppressPackageStartupMessages(library(psBayesborrow))
  rc <- 13; nc <- 30; rt <- 18; nt <- 30; rh <- 20 + 15 + 25; nh <- 80 + 60 + 90
  ind <- function(r, n) c(rep(1L, r), rep(0L, n - r))
  # commensurate.bin() needs >= 1 covariate: with y ~ 1 it subsets data.out[, c("y")] which drops to a vector and
  # stops with "incorrect number of dimensions". Workaround: a balanced dummy covariate x in {-1, +1} (0 for the odd
  # one out) that sums to zero inside every arm x outcome cell, so its MLE coefficient is exactly 0 and the
  # log-OR is unaffected at the MLE.
  bal <- function(k) { v <- rep(c(-1, 1), length.out = k); if (k %% 2 == 1) v[k] <- 0; v }
  xcell <- function(r, n) c(bal(r), bal(n - r))
  dat <- data.frame(y = c(ind(rt, nt), ind(rc, nc), ind(rh, nh)),
                    x = c(xcell(rt, nt), xcell(rc, nc), xcell(rh, nh)),
                    study = c(rep(1L, nt + nc), rep(0L, nh)),        # 1 = current trial, 0 = external control
                    treat = c(rep(1L, nt), rep(0L, nc), rep(0L, nh)))
  methods <- list(list(prior = "noborrow"), list(prior = "fullborrow"),
                  list(prior = "normal", scale = 0.5), list(prior = "cauchy", scale = 0.5))
  fit <- commensurate.bin(y ~ x, data = dat, method.borrow = methods, chains = 2, iter = 2000, warmup = 1000,
                          alternative = "greater", sig.level = 0.025, seed = 20261019)
  th <- fit$theta; rownames(th) <- th$measure
  pc_mean <- function(so) { e <- rstan::extract(so); mean(plogis(e$gammaCC)) }
  tau_med <- function(so) { e <- rstan::extract(so); if (is.null(e$tau)) NA_real_ else median(e$tau) }
  rhat_max <- function(so) max(rstan::summary(so)$summary[, "Rhat"], na.rm = TRUE)
  so <- fit$stan.obj
  ndiv <- function(so) sum(vapply(rstan::get_sampler_params(so, inc_warmup = FALSE), function(m) sum(m[, "divergent__"]), numeric(1)))
  # closed-form anchors for the two limits: a flat prior on the log-odds is the Haldane Beta(0, 0) prior on p, so
  # without the dummy covariate the no-borrowing control posterior is Beta(rc, nc - rc) (mean rc/nc) and the
  # full-borrowing one is Beta(rc + rh, nc + nh - rc - rh); the balanced covariate moves these only by MC-scale amounts
  list(status = "ok",
       summary = sprintf("commensurate.bin ran 4 configurations; posterior mean log-OR: noborrow %.3f, fullborrow %.3f, HN(0.5) %.3f, HC(0.5) %.3f",
                         th["mean", "noborrow"], th["mean", "fullborrow"], th["mean", "normal0.5"], th["mean", "cauchy0.5"]),
       numbers = list(logOR_mean_noborrow = th["mean", "noborrow"], logOR_mean_fullborrow = th["mean", "fullborrow"],
                      logOR_mean_normal0.5 = th["mean", "normal0.5"], logOR_mean_cauchy0.5 = th["mean", "cauchy0.5"],
                      logOR_sd_noborrow = th["sd", "noborrow"], logOR_sd_normal0.5 = th["sd", "normal0.5"],
                      p_c_mean_noborrow = pc_mean(so$noborrow), p_c_mean_fullborrow = pc_mean(so$fullborrow),
                      p_c_mean_normal0.5 = pc_mean(so$normal0.5), p_c_mean_cauchy0.5 = pc_mean(so$cauchy0.5),
                      tau_sd_median_normal0.5 = tau_med(so$normal0.5), tau_sd_median_cauchy0.5 = tau_med(so$cauchy0.5),
                      reject_normal0.5 = fit$reject[1, "normal0.5"],
                      max_rhat = max(vapply(so, rhat_max, numeric(1))),
                      divergent_normal0.5 = ndiv(so$normal0.5), divergent_cauchy0.5 = ndiv(so$cauchy0.5),
                      p_c_closed_form_noborrow = rc / nc, p_c_closed_form_fullborrow = (rc + rh) / (nc + nh),
                      mle_logOR_current_only = qlogis(rt / nt) - qlogis(rc / nc),
                      mle_logOR_pooled_controls = qlogis(rt / nt) - qlogis((rc + rh) / (nc + nh)),
                      beta_x_mean_normal0.5 = mean(rstan::extract(so$normal0.5)$beta),
                      settings = "y ~ x with a balanced dummy covariate (MLE coefficient 0; the package rejects y ~ 1), external = pooled 60/230, 2 chains x 2000 iter (1000 warmup), seed 20261019, tau ~ HalfNormal(0, 0.5) and HalfCauchy(0, 0.5)"))
}, error = function(e) list(status = "failed", summary = "psBayesborrow smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
