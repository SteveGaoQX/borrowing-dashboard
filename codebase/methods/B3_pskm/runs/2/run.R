# B3 runs/2: the PSKM pipeline written again in base R (no psrwe, no survival package) and compared with psrwe.
#   cd codebase/methods/B3_pskm/runs/2 && Rscript run.R      (about 5 min)
# Formulas (Chen et al. 2022, J Biopharm Stat 32(3), and the RCT extension, Chen et al. 2024, Pharm Stat 23(5)):
#  - PS e(x) = P(current | x), logistic regression (fitted here by Newton-Raphson).
#  - Strata: quintiles of e(x) among all current-trial patients; external patients outside the current range are
#    trimmed; current patients beyond the outer cuts go to stratum 1 or 5.
#  - Similarity r_s: overlap coefficient of the PS densities (Gaussian kernel, bandwidth bw.nrd) of external and current
#    controls in stratum s; 0 when fewer than 10 external patients. Borrowed patients n_s = min(N_ext,s, A r_s / sum r).
#  - Control arm of stratum s: Kaplan-Meier on current controls (weight 1) and external patients (weight n_s / N_ext,s):
#    S(t) = prod over event times u <= t of {1 - d_w(u) / Y_w(u)}, weighted deaths and numbers at risk.
#  - Stratum estimates are combined with weights N_s / sum N (current controls for the control arm, current treated for
#    the treated arm, all current patients for the effect); SE = sqrt(sum w_s^2 SE_s^2).
#  - Effects at tau: KM difference S_T - S_C; RMST difference = integral of S_T - S_C from 0 to tau; log-rank
#    sum over event times <= tau of (d_T - Y_T d / Y), variance sum of Y_T Y_C d (Y - d) / {Y^2 (Y - 1)}.
#  - SEs: "naive" is survfit's: Greenwood when every weight is 1 (no borrowing), otherwise (fractional weights) the
#    infinitesimal jackknife sqrt(sum_i (w_i dS/dw_i)^2), with dS/dw_i = S sum_{u <= t} {d 1(t_i >= u) - Y delta_i
#    1(t_i = u)} / {Y (Y - d)}; within-stratum jackknife (jk), deleting the patients of that arm's fit (control arm:
#    current and external controls); simple jackknife over all patients with the strata and n_s kept (sjk). Factor (n - 1) / n.
# Data: smoke-test data, 5 seeds (20261019 + s), total borrowing A = 30 and 100, tau = 12, 5 strata.
source("../common.R")
TAU <- 12; COVS <- c("x1", "x2", "x3")

## ---- our implementation ------------------------------------------------------------------------
logit_nr <- function(y, X) {                        # Newton-Raphson for logistic regression
  X <- cbind(1, X); b <- rep(0, ncol(X))
  for (it in 1:50) { p <- 1 / (1 + exp(-X %*% b)); W <- as.vector(p * (1 - p))
    step <- solve(crossprod(X, X * W), crossprod(X, y - p)); b <- b + step; if (max(abs(step)) < 1e-12) break }
  as.vector(1 / (1 + exp(-X %*% b)))
}
strata_of <- function(ps, cur, ns = 5) {
  cuts <- quantile(ps[cur], seq(0, 1, length = ns + 1), names = FALSE)
  s <- findInterval(ps, cuts, left.open = TRUE); s[s < 1 | s > ns] <- NA
  s[cur & ps <= cuts[1]] <- 1; s[cur & ps > cuts[ns + 1]] <- ns; s
}
ovl <- function(a, b) {                              # overlap of two Gaussian-kernel densities on [0, 1]
  if (length(a) < 10) return(0)
  x <- c(a, b); lo <- max(0, min(x) - 1e-3); hi <- min(1, max(x) + 1e-3); g <- seq(lo, hi, length.out = 20001)
  kd <- function(v) { h <- bw.nrd(v); colMeans(dnorm(outer(v, g, "-") / h)) / h }
  m <- pmin(kd(a), kd(b)); sum((m[-1] + m[-length(m)]) / 2) * diff(g[1:2])
}
ij_se <- function(time, event, w, t0) {              # infinitesimal-jackknife SE of the weighted KM at t0
  ut <- sort(unique(time[event == 1 & time <= t0])); S <- 1; D <- numeric(length(time))
  for (u in ut) { Y <- sum(w[time >= u]); d <- sum(w[time == u & event == 1]); S <- S * (1 - d / Y)
    D <- D + (d * (time >= u) - Y * (event == 1 & time == u)) / (Y * (Y - d)) }
  sqrt(sum((w * S * D)^2))
}
wkm <- function(time, event, w, grid) {             # weighted KM at grid points, and Greenwood SE
  ut <- sort(unique(time[event == 1])); S <- 1; gw <- 0; Sv <- numeric(length(ut)); Gv <- Sv
  for (k in seq_along(ut)) { Y <- sum(w[time >= ut[k]]); d <- sum(w[time == ut[k] & event == 1])
    S <- S * (1 - d / Y); gw <- gw + if (Y > d) d / (Y * (Y - d)) else 0; Sv[k] <- S; Gv[k] <- gw }
  i <- findInterval(grid, ut); list(S = ifelse(i == 0, 1, Sv[pmax(i, 1)]), se = ifelse(i == 0, 0, Sv[pmax(i, 1)] * sqrt(Gv[pmax(i, 1)])))
}
rmst_w <- function(time, event, w) {                 # integral of the weighted KM from 0 to TAU
  ut <- sort(unique(time[event == 1 & time <= TAU])); knots <- c(0, ut, TAU)
  S <- wkm(time, event, w, knots[-length(knots)])$S; sum(S * diff(knots))
}
lrk_w <- function(tc, ec, wc, tt, et) {              # weighted log-rank O - E (treated) and variance up to TAU
  ut <- sort(unique(c(tc[ec == 1], tt[et == 1]))); ut <- ut[ut <= TAU]; oe <- 0; v <- 0
  for (u in ut) { Yc <- sum(wc[tc >= u]); Yt <- sum(tt >= u); Y <- Yc + Yt
    d <- sum(wc[tc == u & ec == 1]) + sum(tt == u & et == 1); dt <- sum(tt == u & et == 1)
    oe <- oe + dt - Yt * d / Y; if (Y > 1) v <- v + Yt * (d / Y) * (1 - d / Y) * Yc / (Y - 1) }
  c(oe, v)
}
# stratum pieces from a data frame with columns time, event, cur (1/0), trt (1/0), s; nb = borrowed per stratum
stratum_est <- function(x, nb) {
  out <- matrix(NA, 5, 5, dimnames = list(NULL, c("SC", "ST", "rmst", "oe", "v")))
  for (s in 1:5) { c1 <- x[x$s == s & x$cur == 1 & x$trt == 0, ]; c0 <- x[x$s == s & x$cur == 0, ]; t1 <- x[x$s == s & x$cur == 1 & x$trt == 1, ]
    cc <- if (nb[s] > 0) rbind(c1, c0) else c1; w <- c(rep(1, nrow(c1)), if (nb[s] > 0) rep(nb[s] / nrow(c0), nrow(c0)))
    out[s, ] <- c(wkm(cc$time, cc$event, w, TAU)$S, wkm(t1$time, t1$event, rep(1, nrow(t1)), TAU)$S,
                  rmst_w(t1$time, t1$event, rep(1, nrow(t1))) - rmst_w(cc$time, cc$event, w),
                  lrk_w(cc$time, cc$event, w, t1$time, t1$event)) }
  out
}
combine <- function(est, W) c(SC = sum(W$c * est[, "SC"]), ST = sum(W$t * est[, "ST"]), km = sum(W$a * (est[, "ST"] - est[, "SC"])),
                              rmst = sum(W$a * est[, "rmst"]), oe = sum(W$a * est[, "oe"]))

## ---- compare with psrwe ------------------------------------------------------------------------
rows <- list()
for (seed in 20261019 + 1:5) for (A in c(30, 100)) {
  set.seed(seed); d <- sim_smoke()
  ps <- psrwe_est(d, v_covs = COVS, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                  ps_method = "logistic", nstrata = 5, stra_ctl_only = FALSE, trim_ab = "both")
  bor <- psrwe_borrow(ps, total_borrow = A, method = "distance", metric = "ovl", min_n0 = 10)
  pd <- bor$data
  # ours, from the raw data
  e <- logit_nr(d$grp, as.matrix(d[COVS])); s <- strata_of(e, d$grp == 1)
  x <- data.frame(time = d$time, event = d$event, cur = d$grp, trt = as.integer(d$arm == "treatment"), s = s, ps = e)
  key <- function(z) paste(round(z$time, 10), z$event, z$cur, z$trt)
  m <- match(key(x), key(data.frame(time = pd$time, event = pd$event, cur = pd[["_grp_"]], trt = pd[["_arm_"]])))
  r <- sapply(1:5, function(k) ovl(x$ps[x$s %in% k & x$cur == 0], x$ps[x$s %in% k & x$cur == 1 & x$trt == 0]))
  n0 <- sapply(1:5, function(k) sum(x$s %in% k & x$cur == 0))
  nb_ours <- pmin(n0, A * r / sum(r))
  x <- x[!is.na(x$s), ]
  W <- list(c = prop.table(table(factor(x$s[x$cur == 1 & x$trt == 0], 1:5))), t = prop.table(table(factor(x$s[x$cur == 1 & x$trt == 1], 1:5))),
            a = prop.table(table(factor(x$s[x$cur == 1], 1:5))))
  nb <- bor$Borrow$N_Borrow                         # the estimator part uses psrwe's n_s, so that it is tested on its own
  est <- stratum_est(x, nb); th <- combine(est, W)
  # SEs: Greenwood (naive), jk within stratum, sjk over all patients
  jk_s <- function(f) {                             # per-stratum jackknife SE of statistic f, deleting each control
    sapply(1:5, function(k) { z <- x[x$s == k & x$trt == 0, ]; full <- f(z, nb[k]); n <- nrow(z)
      jk <- sapply(seq_len(n), function(i) f(z[-i, ], nb[k])); sqrt((n - 1) / n * sum((jk - full)^2)) }) }
  f_sc <- function(z, b) { c1 <- z[z$cur == 1 & z$trt == 0, ]; c0 <- z[z$cur == 0, ]; cc <- if (b > 0) rbind(c1, c0) else c1
    wkm(cc$time, cc$event, c(rep(1, nrow(c1)), if (b > 0) rep(b / nrow(c0), nrow(c0))), TAU)$S }
  se_jk_c <- sqrt(sum(W$c^2 * jk_s(f_sc)^2))
  sj <- sapply(seq_len(nrow(x)), function(i) combine(stratum_est(x[-i, ], nb), W)); n <- nrow(x)
  se_sjk <- sqrt((n - 1) / n * rowSums((sj - th)^2))
  gw <- sapply(1:5, function(k) { c1 <- x[x$s == k & x$cur == 1 & x$trt == 0, ]; c0 <- x[x$s == k & x$cur == 0, ]
    cc <- if (nb[k] > 0) rbind(c1, c0) else c1; w <- c(rep(1, nrow(c1)), if (nb[k] > 0) rep(nb[k] / nrow(c0), nrow(c0)))
    if (all(w == round(w))) wkm(cc$time, cc$event, w, TAU)$se else ij_se(cc$time, cc$event, w, TAU) })
  se_naive_c <- sqrt(sum(W$c^2 * gw^2))
  # psrwe
  ov <- function(r) at(r$Overall_Estimate, TAU)
  k_n <- psrwe_survkm(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  k_j <- psrwe_survkm(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "jk")
  k_s <- psrwe_survkm(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "sjk")
  l_n <- psrwe_survlrk(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  l_s <- psrwe_survlrk(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "sjk")
  r_s <- psrwe_survrmst(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "sjk")
  rows[[length(rows) + 1]] <- data.frame(seed = seed, A = A,
    ps = max(abs(x$ps - pd[["_ps_"]][m[!is.na(s)]])),
    strata = sum(x$s != as.integer(pd[["_strata_"]][m[!is.na(s)]]), na.rm = TRUE) + abs(sum(!is.na(s)) - sum(!is.na(pd[["_strata_"]]))),
    ovl = max(abs(r - bor$Borrow$Distance)), nborrow_rule = max(abs(pmin(n0, A * bor$Borrow$Distance / sum(bor$Borrow$Distance)) - nb)),
    nborrow_ours = max(abs(nb_ours - nb)),
    km_ctl = abs(th[["SC"]] - ov(k_n$Control)$Mean), km_trt = abs(th[["ST"]] - ov(k_n$Treatment)$Mean),
    km_eff = abs(th[["km"]] - ov(k_n$Effect)$Mean), rmst = abs(th[["rmst"]] - ov(r_s$Effect)$Mean),
    lrk = abs(th[["oe"]] - ov(l_n$Effect)$Mean),
    lrk_var = abs(sqrt(sum(W$a^2 * est[, "v"])) - ov(l_n$Effect)$StdErr),
    se_naive_ctl = abs(se_naive_c - ov(k_n$Control)$StdErr), se_jk_ctl = abs(se_jk_c - ov(k_j$Control)$StdErr),
    se_sjk_km = abs(se_sjk[["km"]] - ov(k_s$Effect)$StdErr), se_sjk_rmst = abs(se_sjk[["rmst"]] - ov(r_s$Effect)$StdErr),
    se_sjk_lrk = abs(se_sjk[["oe"]] - ov(l_s$Effect)$StdErr),
    theta_km = th[["km"]], theta_rmst = th[["rmst"]], se_sjk_rmst_value = se_sjk[["rmst"]])
  cat(sprintf("seed %d A %3d done\n", seed, A))
}
tab <- do.call(rbind, rows)
cmp("propensity scores (Newton-Raphson) = psrwe", tab$ps, 0, 1e-8)
cmp("strata (quintiles of current PS, trimming) = psrwe, count of differences", tab$strata, 0, 0)
cmp("overlap coefficient per stratum (own kernel density) = psrwe", tab$ovl, 0, 2e-3)
cmp("borrowed patients n_s = min(N_ext, A r_s / sum r) from psrwe's r_s", tab$nborrow_rule, 0, 1e-10)
cmp("borrowed patients n_s from our r_s = psrwe", tab$nborrow_ours, 0, 0.2)
cmp("KM control arm at tau (weighted, combined) = psrwe", tab$km_ctl, 0, 1e-12)
cmp("KM treated arm at tau = psrwe", tab$km_trt, 0, 1e-12)
cmp("KM difference at tau = psrwe", tab$km_eff, 0, 1e-12)
cmp("RMST difference at tau = psrwe", tab$rmst, 0, 1e-10)
cmp("log-rank O - E at tau = psrwe", tab$lrk, 0, 1e-10)
cmp("log-rank SD at tau = psrwe", tab$lrk_var, 0, 1e-10)
cmp("naive SE, control arm (infinitesimal jackknife with borrowing) = psrwe naive", tab$se_naive_ctl, 0, 1e-10)
cmp("within-stratum jackknife SE, control arm = psrwe jk", tab$se_jk_ctl, 0, 1e-10)
cmp("simple jackknife SE, KM difference = psrwe sjk", tab$se_sjk_km, 0, 1e-10)
cmp("simple jackknife SE, RMST difference = psrwe sjk", tab$se_sjk_rmst, 0, 1e-10)
cmp("simple jackknife SE, log-rank = psrwe sjk", tab$se_sjk_lrk, 0, 1e-10)
finish(list(tau = TAU, settings = "5 strata, distance (overlap), min_n0 10, A = 30 and 100, seeds 20261020-20261024", per_data_set = tab))
