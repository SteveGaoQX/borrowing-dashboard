source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A6 EB-rMAP — smoke test of the authors' package EBrmap 1.0 (GitHub squallteo/EBrmap, pure R on top of RBesT),
# binary branch: MAP prior from RBesT::gMAP + automixfit, then EB_rMAP() scans the vague weight w on a 0.01 grid and
# returns, for every possible current response y = 0..n, the smallest w whose two-sided prior-predictive p-value is
# >= ppp_cut; wEB() looks up the observed y. The posterior is the conjugate update of robustify(MAP, weight = w_EB).
row <- "A6"; chosen <- "EBrmap"; pkg <- "EBrmap"
res <- tryCatch({
  # EBrmap 1.0's NAMESPACE imports nothing: EB_rMAP() calls %>%, tibble(), mutate(), filter(), select() from the search
  # path, so dplyr and tibble must be attached first (as the package vignettes do via library(tidyverse)).
  suppressPackageStartupMessages({ library(RBesT); library(dplyr); library(tibble); library(EBrmap) })
  hist <- data.frame(study = factor(c("H1", "H2", "H3")), r = c(20, 15, 25), n = c(80, 60, 90))
  rc <- 13; nc <- 30; rt <- 18; nt <- 30
  ppp_cut <- 0.80                                         # gamma; MDS-1 adapter M2 pins 0.80 (paper Sec 3.2, binary)
  set.seed(20261019)
  map_mcmc <- gMAP(cbind(r, n - r) ~ 1 | study, data = hist, family = binomial,
                   tau.dist = "HalfNormal", tau.prior = 0.5, beta.prior = 2,
                   chains = 2, iter = 2000, warmup = 500)
  map_hat <- automixfit(map_mcmc)
  vague <- mixbeta(c(1, 1, 1))                            # Beta(1, 1)
  obj <- EB_rMAP(map_hat, vague, ppp_cut = ppp_cut, n = nc)
  w_vague <- wEB(obj, rc)                                 # weight of the VAGUE component (0 = full borrowing)
  rmap <- robustify(map_hat, weight = w_vague, mean = 0.5, n = 1)   # same call EB_rMAP uses internally (Beta(1,1))
  post_c <- postmix(rmap, r = rc, n = nc)
  post_t <- mixbeta(c(1, 1 + rt, 1 + nt - rt))
  # independent re-computation of the weight for the observed y only (two-sided ppp, same grid)
  grid <- seq(0, 1, 0.01)
  ppp <- vapply(grid, function(w) { pl <- pmix(preddist(robustify(map_hat, weight = w, mean = 0.5, n = 1), n = nc), rc)
                                    if (pl < 0.5) 2 * pl else 2 * (1 - pl) }, numeric(1))
  w_check <- if (any(ppp >= ppp_cut)) min(grid[ppp >= ppp_cut]) else 1
  # monotonicity of the EB weight table: more conflict (y far from the MAP mean) -> larger vague weight
  wd <- as.data.frame(obj$wdt)
  s_post <- summary(post_c)
  list(status = "ok",
       summary = sprintf("EB_rMAP + wEB ran (binary); vague weight at y=%d/%d is %.2f (independent recheck %.2f); posterior p_c mean %.3f",
                         rc, nc, w_vague, w_check, s_post[["mean"]]),
       numbers = list(map_mean = unname(summary(map_hat)[["mean"]]), map_components = ncol(map_hat),
                      ppp_cut = ppp_cut, w_vague = w_vague, w_EB_informative = 1 - w_vague,
                      w_vague_independent_recheck = w_check,
                      ppp_at_w = unname(obj$wdt$ppp_eb[obj$wdt$y == rc]),
                      w_vague_at_y0 = wd$w_eb[wd$y == 0], w_vague_at_y8 = wd$w_eb[wd$y == 8], w_vague_at_y20 = wd$w_eb[wd$y == 20],
                      n_y_full_borrowing = sum(wd$w_eb == 0),
                      ebrmap_ess_elir = unname(ess(rmap, method = "elir")),
                      robust_weight_post = unname(post_c[1, ncol(post_c)]),
                      p_c_post_mean = unname(s_post[["mean"]]), p_c_post_sd = unname(s_post[["sd"]]),
                      p_superiority = unname(pmixdiff(post_t, post_c, 0, lower.tail = FALSE)),
                      gmap_max_rhat = unname(map_mcmc$Rhat.max),
                      settings = "gMAP tau ~ HalfNormal(0.5), beta.prior sd 2, 2 chains x 2000 iter (500 warmup), seed 20261019; vague Beta(1,1); ppp_cut 0.80; w grid 0:0.01:1 (hard-coded in EB_rMAP)"))
}, error = function(e) list(status = "failed", summary = "EBrmap smoke test errored", error = conditionMessage(e), numbers = list()))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
