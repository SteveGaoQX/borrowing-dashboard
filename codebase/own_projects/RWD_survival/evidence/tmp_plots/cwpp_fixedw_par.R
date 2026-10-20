# Fixed-weight comparison vs. Box's p-value weight (PARALLEL)
# One seed per worker via mclapply.

suppressPackageStartupMessages({
  library(survival); library(here); library(dplyr); library(parallel)
})
source(here("R","func","exp_sim_data","21","sim_data.R"))
suppressMessages({source(here("R","func","ppp_method","freq_ppp.R"))})

build_long <- function(sim, cutpts) {
  df <- sim$data
  df$id <- seq_len(nrow(df))
  sp <- survSplit(df, cut=cutpts, end="time", start="t0",
                  event="event", episode="interval")
  sp$censor   <- 1 - sp$event
  sp$interval <- factor(sp$interval - 1)
  sp$expo     <- sp$time - sp$t0
  sp
}

fit_with_w <- function(splitdat, w_ext) {
  splitdat$w_final <- 1
  ext_rows <- splitdat$E == 1
  splitdat$w_final[ext_rows] <- w_ext
  if (w_ext[1] == 0) splitdat <- splitdat[!ext_rows, ]
  fit <- suppressWarnings(glm(
    event ~ X + interval + Z + offset(log(expo)) - 1,
    family = poisson(), data = splitdat, weights = w_final))
  coef(fit)[["Z"]]
}

run_one <- function(s) {
  cutpts <- c(0,6,200)
  sim <- tryCatch(sim_data(seed=s, nt=200, nc=200, ne=500, cutpts=cutpts,
                  truth_tau=12, treat=TRUE, PH=TRUE, censor=TRUE, p_cens=0.2,
                  calc_truth=FALSE,
                  cov_params=list(mu_x=0,sigma_x=0.5),
                  model_params=list(ph_beta0=-1.6, ph_beta1=0.1, ph_alpha=0.2,
                                    nph_beta0=c(-1.6,-2), nph_beta1=0.3, nph_alpha=c(0.2,-0.2)),
                  x_shift=FALSE, y_shift=FALSE), error=function(e) NULL)
  if (is.null(sim)) return(NULL)
  sp <- build_long(sim, cutpts)
  box <- suppressMessages(tryCatch(
    fit_adaptive_ph(data=sim$data, cutpts=cutpts, cov.names="X",
                    treat.flag=TRUE, nsamp_param=5, p_star=1, c_star=0.5,
                    q=20, rmst_tau=12, power_eta=0.95),
    error=function(e) NULL))
  if (is.null(box)) return(NULL)
  g_rct    <- tryCatch(fit_with_w(sp, 0),    error=function(e) NA)
  g_full   <- tryCatch(fit_with_w(sp, 1),    error=function(e) NA)
  g_unif37 <- tryCatch(fit_with_w(sp, 0.37), error=function(e) NA)
  data.frame(seed=s, g_box=box$log_HR,
             g_rct=g_rct, g_full=g_full, g_unif37=g_unif37,
             w_box_avg=mean(box$h_vec, na.rm=TRUE))
}

n_sim <- 60
n_cores <- 12
message(sprintf("starting mclapply n_sim=%d cores=%d", n_sim, n_cores))
t0 <- Sys.time()
out <- mclapply(1:n_sim, run_one, mc.cores=n_cores,
                mc.preschedule=TRUE, mc.set.seed=FALSE)
ok <- !sapply(out, is.null)
res <- do.call(rbind, out[ok])
elapsed <- as.numeric(difftime(Sys.time(), t0, units="mins"))
message(sprintf("done: %d/%d seeds ok, elapsed=%.1f min", nrow(res), n_sim, elapsed))

saveRDS(res, "~/tmp_plots/cwpp_fixedw_res.rds")

message("=== Fixed-weight comparison (n_sim=", nrow(res), ", truth gamma=-0.2) ===")
for (nm in c("g_rct","g_unif37","g_full","g_box")) {
  v <- res[[nm]]
  v <- v[is.finite(v)]
  message(sprintf("%-10s mean=%.4f  bias=%+.4f  SD=%.3f  n=%d",
              nm, mean(v), mean(v)-(-0.2), sd(v), length(v)))
}
message(sprintf("mean Box w_avg: %.3f", mean(res$w_box_avg, na.rm=TRUE)))
