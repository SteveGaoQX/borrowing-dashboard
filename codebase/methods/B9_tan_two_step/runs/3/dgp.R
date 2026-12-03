# Tan et al. (2022) Web Appendix C.1: one simulated hybrid-control trial.
# 2:1 randomisation, 34 trial patients per month; 450 experimental, 225 trial controls; (450 - 225) / w_down = 375
# external controls enrolled over the same period. Entry of the i-th patient of a group = i / its accrual rate.
# Event times Exp(lambda0 HR), loss to follow-up Exp(lambda0 HR p_lost / (1 - p_lost)) (HR = HR_exp for the experimental
# arm, HR_RWD for external controls, 1 for trial controls). The analysis is at the calendar time when trial events plus
# w_down x external events reach 655; later follow-up is censored there and patients not yet enrolled are dropped.
PAR <- list(s = 34, r = 2, n_E = 450, w_down = 0.6, lambda0 = 0.043, p_lost = 0.05, d_target = 655)
gen_tan <- function(hr_e, hr_rwd, P = PAR) {
  n_E <- P$n_E; n_C <- n_E / P$r; n_R <- (n_E - n_C) / P$w_down
  s_E <- P$s * P$r / (P$r + 1); s_C <- P$s / (P$r + 1); s_R <- n_R / (n_E / s_E)
  grp <- function(n, rate, z, e, hr) {
    lam <- P$lambda0 * hr; t <- rexp(n, lam); cc <- rexp(n, lam * P$p_lost / (1 - P$p_lost))
    data.frame(entry = seq_len(n) / rate, y = pmin(t, cc), ev = as.integer(t <= cc), Z = z, E = e)
  }
  d <- rbind(grp(n_E, s_E, 1L, 0L, hr_e), grp(n_C, s_C, 0L, 0L, 1), grp(n_R, s_R, 0L, 1L, hr_rwd))
  cal <- d$entry + d$y; o <- order(cal)
  cum <- cumsum(ifelse(d$E[o] == 1, P$w_down, 1) * d$ev[o])
  t_target <- cal[o][which(cum >= P$d_target - 1e-9)[1]]
  d <- d[d$entry < t_target, ]; cut <- t_target - d$entry
  data.frame(time = pmin(d$y, cut), event = as.integer(d$ev == 1 & d$y <= cut), Z = d$Z, E = d$E)
}
# no borrowing: the same exponential model on the trial alone
no_borrow <- function(d) {
  t <- d[d$E == 0, ]; D1 <- sum(t$event[t$Z == 1]); T1 <- sum(t$time[t$Z == 1]); D0 <- sum(t$event[t$Z == 0]); T0 <- sum(t$time[t$Z == 0])
  c(beta = log((D1 / T1) / (D0 / T0)), se = sqrt(1 / D1 + 1 / D0))
}
