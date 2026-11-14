# Independent rerun of Zhang et al. 2023 Table 4 (exponential TTE simulation), following the authors' 03-Sim_TTE.R
# (repo snapshot codebase/packages/EB_rMAP_scripts, commit ff85dfc) step by step: one fresh gMAP fit per (hazard, replicate),
# seed s + 712. Reviewer's own script (2026-11-13); does not use any file from the uploaded zip.
suppressPackageStartupMessages({library(RBesT); library(parallel)})
args <- commandArgs(TRUE); out <- args[1]; ncores <- as.integer(args[2]); nsim <- if (length(args) >= 3) as.integer(args[3]) else 1000L
hist_exp <- c(5, 10, 15, 20); hist_haz <- 0.4; curr_exp <- 30; curr_haz <- c(0.3, 0.4, 0.5, 0.6, 0.7)
Qcut <- 0.5; Pcut <- 0.9; ppp_cut <- 0.75; w_vec <- c(0, 0.5, 1); npostdist <- 20000
one <- function(i) {
  h <- grid$h[i]; s <- grid$s[i]
  tryCatch({
    set.seed(s + 712)
    hist_r <- rpois(rep(1, 4), hist_haz * hist_exp)
    histdt <- data.frame(study = 1:4, r = hist_r, exp = hist_exp)
    map_mcmc <- suppressWarnings(suppressMessages(gMAP(r ~ 1 + offset(log(exp)) | study, data = histdt, family = poisson,
                     tau.dist = "HalfNormal", tau.prior = cbind(0, 0.5), beta.prior = cbind(0, 10))))
    map_hat <- suppressWarnings(automixfit(map_mcmc))
    curr_r <- rpois(1, curr_haz[h] * curr_exp)
    w <- seq(0, 1, 0.01); ppp <- rep(NA, length(w))
    for (k in seq_along(w)) {
      rmap <- robustify(map_hat, weight = w[k], mean = summary(map_hat)[4], n = 1)
      p_lower <- pmix(preddist(rmap, n = curr_exp), curr_r)
      ppp[k] <- ifelse(p_lower < 0.5, 2 * p_lower, 2 * (1 - p_lower))
    }
    ok <- which(ppp >= ppp_cut); w_eb <- if (length(ok) == 0) 1 else min(w[ok])
    w_rmap <- c(w_eb, w_vec); d <- e <- rep(NA_real_, 4)
    for (k in 1:4) {
      rmap <- robustify(map_hat, weight = w_rmap[k], mean = summary(map_hat)[4], n = 1)
      post <- rmix(mix = postmix(rmap, n = curr_exp, m = curr_r / curr_exp), n = npostdist)
      e[k] <- median(post); d[k] <- (mean(post < Qcut) > Pcut)
    }
    data.frame(hazard = curr_haz[h], replicate = s, hist_r = paste(hist_r, collapse = "/"), events = curr_r, w_eb = w_eb,
               vague_mean = unname(summary(map_hat)[4]), ncomp = ncol(map_hat),
               d_EB = d[1], d_MAP = d[2], d_rMAP50 = d[3], d_Vague = d[4],
               e_EB = e[1], e_MAP = e[2], e_rMAP50 = e[3], e_Vague = e[4], error = "")
  }, error = function(err) data.frame(hazard = curr_haz[h], replicate = s, hist_r = NA, events = NA, w_eb = NA, vague_mean = NA, ncomp = NA,
               d_EB = NA, d_MAP = NA, d_rMAP50 = NA, d_Vague = NA, e_EB = NA, e_MAP = NA, e_rMAP50 = NA, e_Vague = NA,
               error = conditionMessage(err)))
}
grid <- expand.grid(s = seq_len(nsim), h = seq_along(curr_haz))
cat("RBesT", as.character(packageVersion("RBesT")), "rstan", as.character(packageVersion("rstan")), R.version.string, "cores", ncores, "tasks", nrow(grid), "\n")
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(grid)), one, mc.cores = ncores, mc.preschedule = FALSE)
bad <- !vapply(res, is.data.frame, TRUE); if (any(bad)) stop(sum(bad), " tasks returned no data frame: ", paste(head(unlist(lapply(res[bad], as.character)), 3), collapse = " | "))
x <- do.call(rbind, res); write.csv(x, out, row.names = FALSE)
cat("done", nrow(x), "rows; errors:", sum(nzchar(x$error)), "; minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
