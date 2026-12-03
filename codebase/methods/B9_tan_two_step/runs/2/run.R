# B9 runs/2: the Cox two-step (TAN_method, code/TAN_method.R) against a weighted Cox model written in base R.
#   cd codebase/methods/B9_tan_two_step/runs/2 && Rscript run.R      (a few seconds)
# Same 20 data sets as runs/1 (no tied times), c = 10, power_eta = 0.975 (one-sided alpha 0.025), RMST horizon 24.
# coxph with non-integer weights returns the robust variance unless robust = FALSE; TAN_method uses that default.
# Ours: Newton-Raphson on the weighted Breslow partial likelihood l(b) = sum_i w_i d_i {b x_i - log S0(t_i)},
# S0(t) = sum_{k at risk} w_k exp(b x_k); model-based variance 1 / I(b); robust variance I^-1 sum_i (w_i U_i)^2 I^-1 with
# U_i the score residual; Breslow baseline Lambda0(t) = sum_{t_j <= t} w_j d_j / S0(t_j), S(t | x) = exp(-Lambda0 e^{b x}).
source("../common.R")
S <- 20; DRIFT <- c(0.8, 1, 1.1, 1.5); C <- 10; TAU <- 24
cox1 <- function(time, event, x, w) {
  o <- order(time); time <- time[o]; event <- event[o]; x <- x[o]; w <- w[o]; stopifnot(!anyDuplicated(time[event == 1]))
  fit <- function(b) { r <- w * exp(b * x); s0 <- rev(cumsum(rev(r))); s1 <- rev(cumsum(rev(r * x)))
    xb <- s1 / s0; list(r = r, s0 = s0, xb = xb, U = sum(w * event * (x - xb)), I = sum(w * event * (xb - xb^2))) }
  b <- 0; for (it in 1:50) { f <- fit(b); step <- f$U / f$I; b <- b + step; if (abs(step) < 1e-13) break }
  f <- fit(b)
  dl <- w * event / f$s0                                   # Breslow increments at each (ordered) time
  # score residual U_i = d_i (x_i - xb(t_i)) - exp(b x_i) sum_{j <= i} w_j d_j (x_i - xb(t_j)) / S0(t_j)
  Ui <- event * (x - f$xb) - exp(b * x) * (x * cumsum(dl) - cumsum(dl * f$xb))
  list(b = b, se_model = sqrt(1 / f$I), se_robust = sqrt(sum((w * Ui)^2)) / f$I, time = time, L0 = cumsum(dl))
}
rmst_cox <- function(m, xv, tau) {                        # integral of exp(-Lambda0(t) e^{b x}) from 0 to tau
  k <- m$time < tau; tt <- c(0, m$time[k], tau); Sv <- c(1, exp(-m$L0[k] * exp(m$b * xv)))
  sum(Sv * diff(tt))
}
rows <- list()
for (s in 0:(S - 1)) {
  set.seed(20261019 + s); d <- sim_smoke(drift = DRIFT[s %% 4 + 1])
  tm <- COX$TAN_method(d, c_adj_TAN = C, rmst_tau = TAU, power_eta = 0.975)
  ctl <- d[d$Z == 0, ]; m1 <- cox1(ctl$time, ctl$event, ctl$E, rep(1, nrow(ctl)))
  w <- exp(-C * abs(m1$b)); wt <- ifelse(d$E == 1, w, 1); m2 <- cox1(d$time, d$event, d$Z, wt)
  nr <- coxph(Surv(time, event) ~ Z, data = cbind(d, wt), weights = wt, robust = FALSE, control = coxph.control(eps = 1e-14, toler.chol = 1e-15, iter.max = 100))
  rb <- coxph(Surv(time, event) ~ Z, data = cbind(d, wt), weights = wt, control = coxph.control(eps = 1e-14, toler.chol = 1e-15, iter.max = 100))
  e <- tan(d, C)
  rows[[s + 1]] <- data.frame(seed = 20261019 + s, drift = DRIFT[s %% 4 + 1], w = unname(tm$w_TAN),
    beta_h = unname(tm$estimate_mean), se_robust = unname(tm$estimate_se), se_model = m2$se_model,
    d_tight = max(abs(c(coef(nr) - m2$b, sqrt(vcov(rb)[1, 1]) - m2$se_robust))),
    d_w = unname(tm$w_TAN) - w, d_b = unname(tm$estimate_mean) - m2$b, d_se_robust = unname(tm$estimate_se) - m2$se_robust,
    d_se_model = unname(sqrt(vcov(nr)[1, 1])) - m2$se_model, d_rmst = unname(tm$est_diff) - (rmst_cox(m2, 1, TAU) - rmst_cox(m2, 0, TAU)),
    d_decision = as.integer(tm$decision) - as.integer(tm$estimate_mean / tm$estimate_se < qnorm(0.025)),
    reject_robust = as.integer(m2$b / m2$se_robust < qnorm(0.025)), reject_model = as.integer(m2$b / m2$se_model < qnorm(0.025)),
    exp_w = e$w_TAN, exp_beta_h = e$beta_h)
}
tab <- do.call(rbind, rows)
# coxph stops at a relative change of the log partial likelihood of 1e-9 (its default), which leaves about 1e-9 in the
# coefficient: TAN_method (defaults) gets 1e-7, coxph converged to 1e-14 gets 1e-10.
cmp("coxph converged to 1e-14: log-HR and default (robust) SE = ours", tab$d_tight, 0, 1e-10)
cmp("coxph(robust = FALSE) SE = our model-based SE", tab$d_se_model, 0, 1e-10)
cmp("TAN_method step 1 weight w = ours", tab$d_w, 0, 1e-7)
cmp("TAN_method step 2 log-HR = ours", tab$d_b, 0, 1e-7)
cmp("TAN_method step 2 SE = our robust (sandwich) SE", tab$d_se_robust, 0, 1e-7)
cmp("TAN_method RMST difference at 24 (survfit) = ours", tab$d_rmst, 0, 1e-6)
cmp("decision = z < qnorm(0.025)", tab$d_decision, 0, 0)
ratio <- tab$se_robust / tab$se_model
cat(sprintf("robust / model-based SE: median %.3f, range %.3f to %.3f; decisions differ in %d of %d\n",
            median(ratio), min(ratio), max(ratio), sum(tab$reject_robust != tab$reject_model), S))
finish(list(c_adj = C, tau = TAU, data_sets = S,
            robust_over_model_se = list(median = median(ratio), min = min(ratio), max = max(ratio)),
            decisions_differ = sum(tab$reject_robust != tab$reject_model),
            cox_vs_exponential = list(w_max_abs_diff = max(abs(tab$w - tab$exp_w)), beta_h_max_abs_diff = max(abs(tab$beta_h - tab$exp_beta_h))),
            per_data_set = tab[, c("seed", "drift", "w", "beta_h", "se_robust", "se_model", "exp_w", "exp_beta_h")]))
