# B6 runs/7, items 1-3 of Steve's merge note, with the tau-integrated prototype (../../code/ps_commensurate_logit.stan).
#   Rscript engine_checks.R          writes engine_checks.json
# 1. sampler: compile time; tau_fixed (new, as A4's survival engine) at its two limits against glm on the runs/1-2
#    matched cohort (weights 1): tau_fixed 1e8 = pooled model, 1e-8 = separate intercepts; |post mean - MLE| <= 0.1 MLE-SE
#    as runs/2; tau_fixed = 0 still gives the stored prototype result (match, Gamma(0.5, 2)) within 2 MC SE.
# 2. weight scale (runs/6 data, all 300 external controls, odds weights PS/(1-PS)): divided by their maximum (psborrow2's
#    vignette) vs rescaled to sum to Kish's n* (PS_SAM); posterior of the log-OR, tau and the risk difference under
#    Gamma(0.5, 0.125) and Gamma(0.001, 0.001); and how much each scale moves when the single largest weight is dropped.
# 3. what to report: per draw, the conditional log-OR beta_trt next to the marginal log-OR of the standardised rates.
suppressPackageStartupMessages({ library(rstan); library(posterior); library(jsonlite) })
here <- getwd(); code <- normalizePath(file.path(here, "..", "..", "code"))
unlink(list.files(code, "\\.rds$", full.names = TRUE))     # time a compile from scratch
t0 <- Sys.time(); mod <- rstan::stan_model(file.path(code, "ps_commensurate_logit.stan"), model_name = "ps_commensurate_logit")
compile_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
covs <- c("cov1", "cov2", "cov3")
fit <- function(d, w, tau_ab = c(0.5, 0.125), tau_fixed = 0, seed = 1, iter = 4000, warmup = 1000) {
  X <- as.matrix(d[covs]); X <- sweep(X, 2, colMeans(X)); cur <- d$study == 1
  sd <- list(N = nrow(d), y = as.integer(d$y), trt = as.numeric(d$treat), ext = as.numeric(d$study == 0), P = 3, X = X, w = as.numeric(w),
             N_cur = sum(cur), X_cur = X[cur, , drop = FALSE], mu0 = 0, sd0 = 1000, sd_trt = 1000, sd_cov = 1000,
             tau_a = tau_ab[1], tau_b = tau_ab[2], tau_fixed = tau_fixed)
  f <- suppressWarnings(rstan::sampling(mod, data = sd, chains = 4, iter = iter, warmup = warmup, seed = seed, refresh = 0,
                                        control = list(adapt_delta = 0.9)))
  dr <- posterior::as_draws_df(as.array(f, pars = c("beta_trt", "tau", "p_control", "p_treatment", "risk_difference")))
  bt <- posterior::subset_draws(posterior::as_draws_array(as.array(f, pars = "beta_trt")))
  marg <- qlogis(dr$p_treatment) - qlogis(dr$p_control)
  list(mean = mean(dr$beta_trt), sd = sd(dr$beta_trt), mcse = unname(posterior::mcse_mean(bt)), rhat = unname(posterior::rhat(bt)),
       divergent = sum(sapply(rstan::get_sampler_params(f, inc_warmup = FALSE), function(x) sum(x[, "divergent__"]))),
       tau_median = median(dr$tau), p_control = mean(dr$p_control), p_treatment = mean(dr$p_treatment),
       rd_mean = mean(dr$risk_difference), rd_sd = sd(dr$risk_difference),
       marginal_logor_mean = mean(marg), conditional_minus_marginal = mean(dr$beta_trt - marg))
}
mle <- function(d, sep) {
  d$ext <- as.integer(d$study == 0)
  g <- glm(as.formula(paste("y ~ treat +", if (sep) "ext +" else "", "cov1 + cov2 + cov3")), family = binomial, data = d)
  c(est = unname(coef(g)["treat"]), se = sqrt(vcov(g)["treat", "treat"]))
}
out <- list(versions = list(rstan = as.character(packageVersion("rstan")), stan = rstan::stan_version(), R = R.version.string),
            compile_seconds = compile_s)

## 1. tau_fixed limits and the tau-random regression, runs/1 matched cohort
d1 <- read.csv(file.path(here, "..", "1", "input_data.csv"))
pooled <- mle(d1, FALSE); separate <- mle(d1, TRUE)
f_big <- fit(d1, rep(1, nrow(d1)), tau_fixed = 1e8, seed = 701)
f_small <- fit(d1, rep(1, nrow(d1)), tau_fixed = 1e-8, seed = 702)
f_rand <- fit(d1, rep(1, nrow(d1)), tau_ab = c(0.5, 2), seed = 703, iter = 7500, warmup = 2500)
ref <- read_json(file.path(here, "..", "..", "code", "prototype_result.json"))$checks$match_gamma_0.5_2$ours
out$item1 <- list(
  tau_fixed_1e8_vs_pooled_glm = list(post = f_big$mean, mle = pooled[["est"]], mle_se = pooled[["se"]],
                                     diff_in_mle_se = abs(f_big$mean - pooled[["est"]]) / pooled[["se"]], divergent = f_big$divergent, rhat = f_big$rhat),
  tau_fixed_1e_8_vs_separate_glm = list(post = f_small$mean, mle = separate[["est"]], mle_se = separate[["se"]],
                                        diff_in_mle_se = abs(f_small$mean - separate[["est"]]) / separate[["se"]], divergent = f_small$divergent, rhat = f_small$rhat),
  tau_random_vs_stored_prototype = list(post = f_rand$mean, mcse = f_rand$mcse, stored = ref$mean, stored_mcse = ref$mcse_mean,
                                        z = abs(f_rand$mean - ref$mean) / sqrt(f_rand$mcse^2 + ref$mcse_mean^2), divergent = f_rand$divergent))

## 2. weight scale, runs/6 data
d6 <- read.csv(file.path(here, "..", "6", "input_data.csv"))
e <- d6$study == 0
ps <- fitted(glm(study ~ cov1 + cov2 + cov3, family = binomial, data = d6)); odds <- (ps / (1 - ps))[e]
kish <- function(w) sum(w)^2 / sum(w^2)
w_max <- odds / max(odds); n_star <- kish(odds); w_kish <- odds * n_star / sum(odds)
stopifnot(max(abs(w_max - d6$w[e])) < 1e-12)
drop1 <- odds[-which.max(odds)]
scale <- list(n_external = sum(e), sum_max_scaled = sum(w_max), kish_n_star = n_star, max_over_median_weight = max(odds) / median(odds),
              drop_largest = list(sum_max_scaled = sum(drop1 / max(drop1)), kish_n_star = kish(drop1)))
wv <- function(w) { v <- rep(1, nrow(d6)); v[e] <- w; v }
f_max <- fit(d6, wv(w_max), seed = 711); f_kish <- fit(d6, wv(w_kish), seed = 712)
g_max <- fit(d6, wv(w_max), tau_ab = c(0.001, 0.001), seed = 714); g_kish <- fit(d6, wv(w_kish), tau_ab = c(0.001, 0.001), seed = 715)
out$item2 <- list(scale = scale, max_scaled = f_max, kish = f_kish, max_scaled_gamma_0.001 = g_max, kish_gamma_0.001 = g_kish)

## 3. conditional vs marginal log-OR: in every fit above
out$item3 <- lapply(list(match_tau_random = f_rand, weight_max = f_max, weight_kish = f_kish),
                    function(f) f[c("mean", "marginal_logor_mean", "conditional_minus_marginal", "p_control", "p_treatment", "rd_mean")])
write_json(out, "engine_checks.json", auto_unbox = TRUE, digits = 8, pretty = TRUE)
str(out[c("compile_seconds", "item1")], digits.d = 4); str(out$item2$scale, digits.d = 4)
for (k in c("max_scaled", "kish", "max_scaled_gamma_0.001", "kish_gamma_0.001")) with(out$item2[[k]], cat(sprintf("%-22s logOR %.3f (sd %.3f)  tau med %.3g  RD %.4f (sd %.4f)  div %d\n", k, mean, sd, tau_median, rd_mean, rd_sd, divergent)))
for (k in names(out$item3)) with(out$item3[[k]], cat(sprintf("%-16s conditional %.3f  marginal %.3f  gap %.3f\n", k, mean, marginal_logor_mean, conditional_minus_marginal)))
