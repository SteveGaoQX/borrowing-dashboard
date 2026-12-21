# B3 runs/3: pskm_fast() against psrwe's own "sjk" (simple jackknife) and "naive" on the first replicate of a
# configuration, full paper size (3,600 patients; psrwe takes about 7 min per test).
#   Rscript check_fastjk.R <config 2-7 or 9-14>      writes results/check_<name>.csv
suppressPackageStartupMessages({ library(psrwe) }); source("dgp.R"); source("fastjk.R"); source("configs.R")
a <- as.integer(commandArgs(TRUE)); cf <- CONFIGS[a, ]; covs <- c(paste0("X", 1:5), paste0("W", 1:3)); dir.create("results", showWarnings = FALSE)
set.seed(20261203 + 100000 * a + 1); d <- gen(cf$scen, cf$alt, PAR$b0, PAR$bc0, PAR$h)
ps <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                ps_method = "logistic", nstrata = cf$K, stra_ctl_only = FALSE, trim_ab = "both")
bor <- psrwe_borrow(ps, total_borrow = PAR$A, method = "distance", metric = "ovl")
at <- function(x) { o <- x$Effect$Overall_Estimate; o[abs(o$T - PAR$tau) < 1e-9, ] }
run <- function(f, se) at(f(bor, pred_tp = PAR$tau, v_time = "time", v_event = "event", stderr_method = se))
p <- list(km = run(psrwe_survkm, "sjk"), rmst = run(psrwe_survrmst, "sjk"), lrk = run(psrwe_survlrk, "sjk"), lrk_naive = run(psrwe_survlrk, "naive"))
f <- pskm_fast(bor$data, bor$Borrow$N_Borrow, PAR$tau)
out <- data.frame(config = cf$name, theta = max(abs(c(p$km$Mean, p$rmst$Mean, p$lrk$Mean) - f[c("km", "rmst", "lrk")])),
                  se_jk = max(abs(c(p$km$StdErr, p$rmst$StdErr, p$lrk$StdErr) - f[c("jk_km", "jk_rmst", "jk_lrk")])),
                  se_conv_lrk = abs(p$lrk_naive$StdErr - f[["conv_lrk"]]))
write.csv(out, sprintf("results/check_%s.csv", cf$name), row.names = FALSE); print(out)
