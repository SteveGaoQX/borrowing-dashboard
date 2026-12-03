# B9 runs/1: the chosen exponential two-step (tan_exp_twostep, code/run_M6_TAN.R) against numerical fits of the same model.
#   cd codebase/methods/B9_tan_two_step/runs/1 && Rscript run.R      (a few seconds)
# 20 data sets from the smoke-test generator (seed 20261019 + s, s = 0..19; s = 0 is the smoke-test data set), external
# drift 0.8, 1, 1.1 or 1.5 in turn so that w runs from about 0 to 1; c = 10, one-sided alpha 0.025, tau = 24.
# References: glm(event ~ x + offset(log(time)), poisson) (the exponential model as a Poisson GLM, converged to 1e-14) and
# survreg(dist = "exponential"), both with case weights w for external patients in step 2; c = 0 (w = 1) must equal full
# pooling and c = 1e6 (w = 0) the concurrent trial alone; the RMST difference is checked by numerical integration.
source("../common.R")
S <- 20; DRIFT <- c(0.8, 1, 1.1, 1.5); C <- 10
gctl <- glm.control(epsilon = 1e-14, maxit = 100)
# glm's vcov uses the working weights of the iteration before the last, so its SE can be off by about 1e-8 after
# convergence; a second fit started at the converged coefficients removes that.
pois <- function(f, d, w = NULL) { d$w <- if (is.null(w)) 1 else w
  g <- suppressWarnings(glm(f, family = poisson, data = d, weights = w, control = gctl))
  g <- suppressWarnings(glm(f, family = poisson, data = d, weights = w, start = coef(g), control = gctl))
  c(b = unname(coef(g)[2]), se = unname(sqrt(vcov(g)[2, 2]))) }
expo <- function(f, d, w = NULL) { d$w <- if (is.null(w)) 1 else w
  g <- survreg(f, data = d, weights = w, dist = "exponential", control = survreg.control(rel.tolerance = 1e-12, iter.max = 100))
  c(b = -unname(coef(g)[2]), se = unname(sqrt(vcov(g)[2, 2]))) }
rows <- list()
for (s in 0:(S - 1)) {
  set.seed(20261019 + s); d <- sim_smoke(drift = DRIFT[s %% 4 + 1])
  r <- tan(d, C); stopifnot(r$status == "ok")
  wt <- ifelse(d$E == 1, r$w_TAN, 1); ctl <- d[d$Z == 0, ]
  p1 <- pois(event ~ E + offset(log(time)), ctl); s1 <- expo(Surv(time, event) ~ E, ctl)
  p2 <- pois(event ~ Z + offset(log(time)), d, wt); s2 <- expo(Surv(time, event) ~ Z, d, wt)
  full <- pois(event ~ Z + offset(log(time)), d); conc <- pois(event ~ Z + offset(log(time)), d[d$E == 0, ])
  r0 <- tan(d, 0); rinf <- tan(d, 1e6)
  S_rmst <- function(l) integrate(function(t) exp(-l * t), 0, 24, rel.tol = 1e-12)$value
  rows[[s + 1]] <- data.frame(seed = 20261019 + s, drift = DRIFT[s %% 4 + 1], w = r$w_TAN, beta_h = r$beta_h, se_h = r$se_h,
    b1_glm = r$beta_ext - p1[["b"]], se1_glm = r$se_beta_ext - p1[["se"]], b1_survreg = r$beta_ext - s1[["b"]], se1_survreg = r$se_beta_ext - s1[["se"]],
    w_formula = r$w_TAN - exp(-C * abs(r$beta_ext)),
    b2_glm = r$beta_h - p2[["b"]], se2_glm = r$se_h - p2[["se"]], b2_survreg = r$beta_h - s2[["b"]], se2_survreg = r$se_h - s2[["se"]],
    c0_full = max(abs(c(r0$beta_h - full[["b"]], r0$se_h - full[["se"]]))), cinf_conc = max(abs(c(rinf$beta_h - conc[["b"]], rinf$se_h - conc[["se"]]))),
    rmst = r$rmst_diff - (S_rmst(r$lambda_trt) - S_rmst(r$lambda_hyb_ctl)), z = r$z_score - r$beta_h / r$se_h)
}
tab <- do.call(rbind, rows)
cmp("step 1 log-HR = Poisson GLM", tab$b1_glm, 0, 1e-10)
cmp("step 1 SE = Poisson GLM", tab$se1_glm, 0, 1e-10)
cmp("step 1 log-HR and SE = survreg exponential", c(tab$b1_survreg, tab$se1_survreg), 0, 1e-8)
cmp("weight = exp(-c |step 1 log-HR|)", tab$w_formula, 0, 1e-15)
cmp("step 2 log-HR = weighted Poisson GLM", tab$b2_glm, 0, 1e-10)
cmp("step 2 SE = weighted Poisson GLM (model-based)", tab$se2_glm, 0, 1e-10)
cmp("step 2 log-HR and SE = weighted survreg exponential", c(tab$b2_survreg, tab$se2_survreg), 0, 1e-8)
cmp("c = 0 (w = 1): log-HR and SE = full pooling", tab$c0_full, 0, 1e-10)
cmp("c = 1e6 (w = 0): log-HR and SE = concurrent trial only", tab$cinf_conc, 0, 1e-10)
cmp("RMST difference at 24 = numerical integral", tab$rmst, 0, 1e-8)
cmp("z = log-HR / SE", tab$z, 0, 1e-12)
finish(list(c_adj = C, tau = 24, data_sets = S, weights = list(min = min(tab$w), max = max(tab$w)),
            per_data_set = tab[, c("seed", "drift", "w", "beta_h", "se_h")]))
