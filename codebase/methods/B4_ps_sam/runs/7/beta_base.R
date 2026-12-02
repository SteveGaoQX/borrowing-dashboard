# B4 runs/7 (decision 2): add the Beta(1, 1) base of the paper's section 2.2 to the binary PS prior, or not?
# PS_prior.beta (Weighting) gives Beta(S, n* - S), S = sum of the scaled weights of the responders; the paper writes
# Beta(1 + S, 1 + n* - S). The base adds one responder and one non-responder: prior mean (1 + S) / (2 + n*) instead of
# S / n*, prior sample size n* + 2 instead of n*. For each example dataset and trim range: both priors, the SAM weight
# (LRT, delta 0.15), the posterior of the control rate (vague component Beta(1, 1)), and the exact type I error of
# P(p_t > p_c) > 0.975 over true control rates 0.1 ... 0.6 (100 treated, 50 controls, treatment Beta(1, 1)).
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
setwd(here); source(file.path("..", "common.R"))
suppressPackageStartupMessages(library(SAMprior))
sam_post <- function(ab, xc, nc, delta = 0.15) {
  ip <- RBesT::mixbeta(c(1, ab[1], ab[2]))
  w <- SAMprior::SAM_weight(if.prior = ip, delta = delta, method.w = "LRT", n = nc, r = xc)
  pr <- RBesT::mixbeta(c(w, ab[1], ab[2]), c(1 - w, 1, 1))
  po <- RBesT::postmix(pr, n = nc, r = xc)
  list(w = w, post = po, mean = unname(summary(po)["mean"]), sd = unname(summary(po)["sd"]), w_post = unname(po[1, 1]))
}
type1 <- function(ab, nc = 50, nt = 100, ps = seq(0.1, 0.6, by = 0.05)) {
  dec <- matrix(FALSE, nc + 1, nt + 1)
  for (xc in 0:nc) { pc <- sam_post(ab, xc, nc)$post
    for (xt in 0:nt) dec[xc + 1, xt + 1] <- RBesT::pmixdiff(RBesT::mixbeta(c(1, 1 + xt, 1 + nt - xt)), pc, 0, lower.tail = FALSE) > 0.975 }
  vapply(ps, function(p) sum(outer(dbinom(0:nc, nc, p), dbinom(0:nt, nt, p)) * dec), numeric(1))
}
rows <- list(); t1 <- list()
for (nm in c("synthetic_pscl_balanced_v1", "synthetic_pscl_imbalanced_v1", "synthetic_pscl_poor_overlap_v1")) {
  ds <- load_ds(nm)
  for (tr in list(c(0.1, 0.9), c(0.01, 0.99))) {
    r <- recompute_ps_prior(ds, tr); xc <- sum(r$yc); nc <- length(r$yc)
    for (base in c(0, 1)) {
      ab <- r$beta + base; s <- sam_post(ab, xc, nc)
      rows[[length(rows) + 1]] <- data.frame(dataset = sub("synthetic_pscl_|_v1", "", nm), trim = paste(tr, collapse = "-"), base = base,
        nstar = r$nstar, a = ab[1], b = ab[2], prior_mean = ab[1] / sum(ab), prior_n = sum(ab), current = sprintf("%d/%d", xc, nc),
        sam_weight = s$w, post_mean = s$mean, post_sd = s$sd, post_informative_weight = s$w_post)
    }
    if (nm == "synthetic_pscl_poor_overlap_v1" || identical(tr, c(0.1, 0.9))) {
      a0 <- type1(r$beta); a1 <- type1(r$beta + 1)
      t1[[length(t1) + 1]] <- list(dataset = nm, trim = tr, nstar = r$nstar, p = seq(0.1, 0.6, by = 0.05),
                                   type1_without = a0, type1_with = a1, max_abs_diff = max(abs(a1 - a0)))
      cat(sprintf("%s trim %s n* %.1f: type I max without %.4f, with %.4f; largest |difference| %.4f\n", nm,
                  paste(tr, collapse = "-"), r$nstar, max(a0), max(a1), max(abs(a1 - a0))))
    }
  }
}
d <- do.call(rbind, rows); print(d, digits = 4, row.names = FALSE)
# all retained external controls without response: Beta(0, n*) is improper, the base makes it Beta(1, 1 + n*)
ds <- load_ds("synthetic_pscl_poor_overlap_v1"); r <- recompute_ps_prior(ds)
zero <- sam_post(c(0, r$nstar) + 1, sum(r$yc), length(r$yc))
cat(sprintf("all-zero history, with the base: prior Beta(1, %.2f), SAM weight %.3f, posterior mean %.3f\n", 1 + r$nstar, zero$w, zero$mean))
write.csv(d, file.path(here, "beta_base.csv"), row.names = FALSE)
jsonlite::write_json(list(table = d, type1 = t1, all_zero_with_base = list(prior = c(1, 1 + r$nstar), sam_weight = zero$w, post_mean = zero$mean)),
                     file.path(here, "beta_base.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE)
