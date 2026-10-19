source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A5 robust MAP — smoke test of RBesT (gMAP -> automixfit -> robustify -> postmix) on a tiny binary example.
# Same call chain as the platform engine engines/R/14_engine_rmap.R; settings here are smaller (2 chains x 2000 iter).
row <- "A5"; chosen <- "RBesT"; pkg <- "RBesT"
res <- tryCatch({
  suppressPackageStartupMessages(library(RBesT))
  hist <- data.frame(study = factor(c("H1", "H2", "H3")), r = c(20, 15, 25), n = c(80, 60, 90))
  rc <- 13; nc <- 30; rt <- 18; nt <- 30
  set.seed(20261019)
  map_mcmc <- gMAP(cbind(r, n - r) ~ 1 | study, data = hist, family = binomial,
                   tau.dist = "HalfNormal", tau.prior = 0.5, beta.prior = 2,
                   chains = 2, iter = 2000, warmup = 500)
  tau <- summary(map_mcmc)$tau
  map_hat <- automixfit(map_mcmc)                         # Beta-mixture approximation of the MAP prior
  w_rob <- 0.2                                           # prespecified weight of the vague component
  rmap <- robustify(map_hat, weight = w_rob, mean = 0.5) # vague component Beta(1, 1) (mean 0.5, n = 1 -> Beta(1,1))
  post_c <- postmix(rmap, r = rc, n = nc)
  post_t <- mixbeta(c(1, 1 + rt, 1 + nt - rt))           # treatment arm: Beta(1,1) prior, no borrowing
  K <- ncol(post_c)
  # closed-form check of the conjugate mixture update: weights proportional to w_k * BetaBinomial(rc | a_k, b_k)
  lw <- log(rmap[1, ]) + lbeta(rmap[2, ] + rc, rmap[3, ] + nc - rc) - lbeta(rmap[2, ], rmap[3, ])
  w_post_cf <- exp(lw - max(lw)); w_post_cf <- w_post_cf / sum(w_post_cf)
  mean_cf <- sum(w_post_cf * (rmap[2, ] + rc) / (rmap[2, ] + rmap[3, ] + nc))
  s_post <- summary(post_c)
  p_sup <- pmixdiff(post_t, post_c, 0, lower.tail = FALSE)  # P(p_t - p_c > 0)
  list(status = "ok",
       summary = sprintf("gMAP + robustify(w=0.2) + postmix ran; MAP mean %.3f, robust posterior p_c mean %.3f, P(p_t > p_c) = %.3f",
                         summary(map_hat)[["mean"]], s_post[["mean"]], p_sup),
       numbers = list(tau_post_mean = unname(tau[1, "mean"]), map_components = ncol(map_hat),
                      map_mean = unname(summary(map_hat)[["mean"]]), map_sd = unname(summary(map_hat)[["sd"]]),
                      map_ess_elir = unname(ess(map_hat, method = "elir")),
                      rmap_ess_elir = unname(ess(rmap, method = "elir")),
                      robust_weight_prior = w_rob, robust_weight_post = unname(post_c[1, K]),
                      robust_weight_post_closed_form = unname(w_post_cf[K]),
                      p_c_post_mean = unname(s_post[["mean"]]), p_c_post_mean_closed_form = mean_cf,
                      p_c_post_sd = unname(s_post[["sd"]]),
                      p_c_q025 = unname(qmix(post_c, 0.025)), p_c_q975 = unname(qmix(post_c, 0.975)),
                      p_superiority = unname(p_sup),
                      gmap_max_rhat = unname(map_mcmc$Rhat.max),  # RBesT 1.12.0: $fit is NULL; Rhat.max is stored on the gMAP object
                      settings = "tau ~ HalfNormal(0.5), beta.prior sd 2, 2 chains x 2000 iter (500 warmup), seed 20261019, automixfit default Nc, w_rob 0.2 on Beta(1,1)"))
}, error = function(e) list(status = "failed", summary = "RBesT smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
