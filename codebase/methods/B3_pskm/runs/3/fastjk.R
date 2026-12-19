# Fast versions of the paper's estimators for one data set already stratified by psrwe (pd = psrwe_borrow()$data,
# nb = N_Borrow per stratum). Equal to psrwe's to 1e-12 (runs/2 and check_fastjk.R); about 150 times faster.
# stat3(): stratum statistics at tau from the control pool (current controls weight 1, external weight n_s / N_ext,s)
# and the treated arm: KM difference, RMST difference, log-rank O - E of the treated arm, and the paper's conventional
# variances (Appendix A): weighted Greenwood for the KM difference, the weighted log-rank variance, and for the RMST
# sum over event times u <= tau of (int_u^tau S)^2 d / {Y (Y - d)} for each arm.
stat3 <- function(tc, ec, wc, tt, et, tau) {
  ev <- c(tc[ec == 1 & tc <= tau], tt[et == 1 & tt <= tau]); if (!length(ev)) return(c(km = 0, rmst = 0, lrk = 0, v_km = 0, v_rmst = 0, v_lrk = 0))
  ut <- sort(unique(ev)); dk <- diff(c(0, ut, tau))
  risk <- function(t, w) { o <- order(t); cw <- rev(cumsum(rev(w[o]))); c(cw, 0)[findInterval(ut, t[o], left.open = TRUE) + 1] }
  dead <- function(t, e, w) { k <- e == 1 & t <= tau; out <- numeric(length(ut)); if (!any(k)) return(out)
    s <- rowsum(w[k], t[k]); out[match(as.numeric(rownames(s)), ut)] <- s; out }
  Yc <- risk(tc, wc); Yt <- risk(tt, rep(1, length(tt))); dc <- dead(tc, ec, wc); dt <- dead(tt, et, rep(1, length(tt)))
  Sc <- cumprod(ifelse(Yc > 0, 1 - dc / Yc, 1)); St <- cumprod(ifelse(Yt > 0, 1 - dt / Yt, 1)); Y <- Yc + Yt; d <- dc + dt
  g <- function(d, Y) ifelse(Y > d, d / (Y * (Y - d)), 0)
  tail_area <- function(S) rev(cumsum(rev(S * dk[-1])))           # int_{u_j}^tau S, S constant after each event time
  c(km = St[length(St)] - Sc[length(Sc)], rmst = sum((c(1, St) - c(1, Sc)) * dk),
    lrk = sum(dt - ifelse(Y > 0, Yt * d / Y, 0)),
    v_km = St[length(St)]^2 * sum(g(dt, Yt)) + Sc[length(Sc)]^2 * sum(g(dc, Yc)),
    v_rmst = sum(tail_area(St)^2 * g(dt, Yt)) + sum(tail_area(Sc)^2 * g(dc, Yc)),
    v_lrk = sum(ifelse(Y > 1, Yt * Yc * d * (Y - d) / (Y^2 * (Y - 1)), 0)))
}
# estimates, conventional SEs (paper's formulas) and the simple jackknife SEs (delete each patient; strata, n_s and the
# stratum weights n_k,.,1 / n_.,.,1 kept), Chen et al. 2024 Appendix A = psrwe stderr_method "sjk"
pskm_fast <- function(pd, nb, tau, jackknife = TRUE) {
  pd <- pd[!is.na(pd[["_strata_"]]), ]; s <- as.integer(pd[["_strata_"]]); lev <- seq_len(nlevels(pd[["_strata_"]]))
  wa <- tabulate(s[pd[["_grp_"]] == 1], length(lev)); wa <- wa / sum(wa)
  full <- matrix(0, length(lev), 6); dev <- list()
  for (k in lev) {
    z <- pd[s == k, ]; cur <- z[["_grp_"]] == 1; trt <- z[["_arm_"]] == 1; ctl <- !trt; tm <- z$time; ev <- z$event
    f <- function(drop) { keep <- setdiff(seq_len(nrow(z)), drop); cc <- keep[ctl[keep]]; if (nb[k] <= 0) cc <- cc[cur[cc]]
      n0 <- sum(!cur[cc]); w <- ifelse(cur[cc], 1, nb[k] / n0); tk <- keep[trt[keep]]
      stat3(tm[cc], ev[cc], w, tm[tk], ev[tk], tau) }
    full[k, ] <- f(integer(0))
    if (jackknife) dev[[k]] <- wa[k] * (t(vapply(seq_len(nrow(z)), function(i) f(i)[1:3], numeric(3))) - matrix(full[k, 1:3], nrow(z), 3, byrow = TRUE))
  }
  out <- c(theta = colSums(full[, 1:3, drop = FALSE] * wa), se_conv = sqrt(colSums(full[, 4:6, drop = FALSE] * wa^2)))
  if (jackknife) { dv <- do.call(rbind, dev); n <- nrow(dv); out <- c(out, se_jk = sqrt((n - 1) / n * colSums(dv^2))) }
  names(out) <- c("km", "rmst", "lrk", "conv_km", "conv_rmst", "conv_lrk", if (jackknife) c("jk_km", "jk_rmst", "jk_lrk")); out
}
