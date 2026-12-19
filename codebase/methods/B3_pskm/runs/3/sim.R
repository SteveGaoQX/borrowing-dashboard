# B3 runs/3: one chunk of replicates of one configuration of Tables 4-7 (Chen et al. 2024).
#   Rscript sim.R <config 1-14> <chunk> <reps per chunk>      writes results/<name>_c<chunk>.csv
# Per replicate: psrwe_est (logistic PS on X1-X5, W1-W3; K strata cut on all RCT patients; external patients outside
# the RCT PS range trimmed), psrwe_borrow (A = 200, distance = overlap); psrwe's estimates with stderr_method "naive";
# pskm_fast() for the paper's conventional variances and the simple jackknife (= psrwe "sjk", see check_fastjk.R).
# S0: RCT 400 + 400, no external data, one stratum, no borrowing. Seed 20261203 + 100000 config + replicate.
suppressPackageStartupMessages({ library(psrwe) }); source("dgp.R"); source("fastjk.R"); source("configs.R")
a <- as.integer(commandArgs(TRUE)); cf <- CONFIGS[a[1], ]; chunk <- a[2]; R <- a[3]
covs <- c(paste0("X", 1:5), paste0("W", 1:3)); dir.create("results", showWarnings = FALSE)
at <- function(x) { o <- x$Effect$Overall_Estimate; o[abs(o$T - PAR$tau) < 1e-9, ] }
rows <- list()
for (r in (chunk - 1) * R + seq_len(R)) {
  seed <- 20261203 + 100000 * a[1] + r; set.seed(seed); t0 <- proc.time()[3]
  res <- tryCatch({
    if (cf$K == 0) {
      d <- gen("S1", cf$alt, PAR$b0, PAR$bc0, PAR$h, n_t = 400, n_c = 400, n_e = 0)
      pd <- data.frame(time = d$time, event = d$event, `_grp_` = 1, `_arm_` = as.integer(d$arm == "treatment"),
                       `_strata_` = factor("Stratum 1"), check.names = FALSE)
      f <- pskm_fast(pd, 0, PAR$tau)
      c(f, naive_km = f[["conv_km"]], naive_rmst = f[["conv_rmst"]], naive_lrk = f[["conv_lrk"]], n_borrow = 0, n_trim = 0)
    } else {
      d <- gen(cf$scen, cf$alt, PAR$b0, PAR$bc0, PAR$h)
      ps <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                      ps_method = "logistic", nstrata = cf$K, stra_ctl_only = FALSE, trim_ab = "both")
      bor <- psrwe_borrow(ps, total_borrow = PAR$A, method = "distance", metric = "ovl")
      k <- at(psrwe_survkm(bor, pred_tp = PAR$tau, v_time = "time", v_event = "event", stderr_method = "naive"))
      m <- at(psrwe_survrmst(bor, pred_tp = PAR$tau, v_time = "time", v_event = "event", stderr_method = "naive"))
      l <- at(psrwe_survlrk(bor, pred_tp = PAR$tau, v_time = "time", v_event = "event", stderr_method = "naive"))
      f <- pskm_fast(bor$data, bor$Borrow$N_Borrow, PAR$tau)
      c(f, naive_km = k$StdErr, naive_rmst = m$StdErr, naive_lrk = l$StdErr,
        psrwe_minus_fast = max(abs(c(k$Mean, m$Mean, l$Mean) - f[c("km", "rmst", "lrk")])),
        n_borrow = sum(bor$Borrow$N_Borrow), n_trim = sum(is.na(bor$data[["_strata_"]])))
    }
  }, error = function(e) { message("rep ", r, ": ", conditionMessage(e)); NULL })
  rows[[length(rows) + 1]] <- if (is.null(res)) data.frame(config = cf$name, rep = r, seed = seed, failed = 1) else
    data.frame(config = cf$name, rep = r, seed = seed, failed = 0, t(res), seconds = proc.time()[3] - t0)
}
out <- do.call(rbind, lapply(rows, function(x) { for (v in setdiff(names(rows[[which.max(lengths(rows))]]), names(x))) x[[v]] <- NA; x }))
write.csv(out, sprintf("results/%s_c%02d.csv", cf$name, chunk), row.names = FALSE)
cat(cf$name, "chunk", chunk, ":", sum(out$failed == 0), "of", nrow(out), "replicates\n")
