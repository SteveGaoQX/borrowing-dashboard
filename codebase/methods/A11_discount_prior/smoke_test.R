source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A11 Bayesian discount prior — smoke test of bayesDP::bdpbinomial on a tiny binary example, cross-checked against the
# closed form that engines/R/20_engine_discount_prior.R implements (exact p_hat by quadrature, conjugate Beta posterior).
# Data: historical controls 20/80, current control 13/30, treatment 18/30. Weibull discount function (shape 3, scale 0.135).
row <- "A11"; chosen <- "bayesDP"; pkg <- "bayesDP"
res <- tryCatch({
  suppressPackageStartupMessages(library(bayesDP))
  xh <- 20; nh <- 80; xc <- 13; nc <- 30; xt <- 18; nt <- 30
  a0 <- 1; b0 <- 1; shape <- 3; scale <- 0.135; n_mc <- 20000
  set.seed(20261019)
  fit <- suppressWarnings(bdpbinomial(y_t = xt, N_t = nt, y_c = xc, N_c = nc, y0_c = xh, N0_c = nh,
                                      discount_function = "weibull", alpha_max = 1, fix_alpha = FALSE, a0 = a0, b0 = b0,
                                      number_mcmc = n_mc, weibull_scale = scale, weibull_shape = shape, method = "fixed"))
  alpha_bdp <- as.numeric(fit$posterior_control$alpha_discount); p_hat_bdp <- as.numeric(fit$posterior_control$p_hat)
  pc <- as.numeric(fit$posterior_control$posterior); pt <- as.numeric(fit$posterior_treatment$posterior)
  rd <- as.numeric(fit$final$posterior)   # treatment minus control draws
  # closed form: p_hat = 2 min{P(theta_c < theta_h), 1 - P(.)} under independent Beta(a0 + x, b0 + n - x) posteriors
  p_less <- integrate(function(t) pbeta(t, a0 + xc, b0 + nc - xc) * dbeta(t, a0 + xh, b0 + nh - xh), 0, 1, rel.tol = 1e-10)$value
  p_hat_exact <- 2 * min(p_less, 1 - p_less)
  alpha_exact <- pweibull(p_hat_exact, shape = shape, scale = scale)
  a_post <- a0 + xc + alpha_exact * xh; b_post <- b0 + nc - xc + alpha_exact * (nh - xh)
  mean_exact <- a_post / (a_post + b_post)
  checks <- c(p_hat = abs(p_hat_bdp - p_hat_exact) < 0.01, alpha = abs(alpha_bdp - alpha_exact) < 0.02,
              p_c_mean = abs(mean(pc) - mean_exact) < 0.005)
  if (!all(checks)) stop("bayesDP vs closed form outside tolerance: ", paste(names(checks)[!checks], collapse = ", "))
  list(status = "ok",
       summary = sprintf("bdpbinomial(method='fixed', weibull) p_hat %.4f (exact %.4f), alpha %.4f (exact %.4f), p_c mean %.4f (exact %.4f), P(p_t > p_c) %.4f",
                         p_hat_bdp, p_hat_exact, alpha_bdp, alpha_exact, mean(pc), mean_exact, mean(rd > 0)),
       numbers = list(p_hat_bayesDP = p_hat_bdp, p_hat_exact = p_hat_exact, alpha_bayesDP = alpha_bdp, alpha_exact = alpha_exact,
                      prior_ess_beta_a_plus_b = a0 + b0 + alpha_exact * nh,
                      p_c_post_mean_bayesDP = mean(pc), p_c_post_mean_exact = mean_exact,
                      p_c_post_sd_bayesDP = sd(pc), p_c_post_sd_exact = sqrt(a_post * b_post / ((a_post + b_post)^2 * (a_post + b_post + 1))),
                      p_c_q025 = unname(quantile(pc, 0.025)), p_c_q975 = unname(quantile(pc, 0.975)),
                      p_t_post_mean = mean(pt), rd_post_mean = mean(rd), p_superiority = mean(rd > 0),
                      tolerances = "p_hat 0.01, alpha 0.02, p_c mean 0.005 (as engines/tests/testthat/test-discount-prior.R)",
                      settings = "discount_function weibull, weibull_shape 3, weibull_scale 0.135, alpha_max 1, fix_alpha FALSE, a0 = b0 = 1, method 'fixed', number_mcmc 20000, seed 20261019"))
}, error = function(e) list(status = "failed", summary = "bayesDP smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
