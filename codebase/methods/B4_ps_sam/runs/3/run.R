# B4 runs/3: degenerate weights.   cd codebase/methods/B4_ps_sam/runs/3 && Rscript run.R      (about 10 s)
# w = 1 (binary delta = 1, so theta_h +- delta hit SAMprior's 0.01 / 0.99 clipping and R = 0; continuous delta = 1000 SD):
#   the posterior is the PS-weighted informative prior updated by the current controls alone, by conjugacy:
#   Beta(a + x, b + n - x) (mean, SD, 95 % limits) / normal-normal update.
# w = 0 (binary: external controls made about 90 % responders against 22 / 50 current; continuous: external outcomes
#   shifted by 20 current-control SDs): the posterior equals the platform's NO_BORROW engine on the same data.
# Tolerance 1e-10 (1e-8 for interval limits and for NO_BORROW on the continuous example, whose aggregate view rounds the
# mean to 10 significant digits).
source(file.path("..", "common.R"))
rules <- list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0))
ds <- load_ds("synthetic_pscl_imbalanced_v1"); ref <- recompute_ps_prior(ds); x <- sum(ref$yc); n <- length(ref$yc)
r1 <- run_configuration(env(list(delta = 1), rules = rules), ds)
flag("binary delta = 1: weight > 1 - 1e-12", r1$borrowing$weight$value > 1 - 1e-12)
a <- ref$beta[1] + x; b <- ref$beta[2] + n - x
cmp("binary w = 1: posterior mean, sd = Beta(a + x, b + n - x)", c(r1$estimates$p_control$mean, r1$estimates$p_control$sd),
    c(a / (a + b), sqrt(a * b / ((a + b)^2 * (a + b + 1)))), 1e-10)
cmp("binary w = 1: 95 % limits = qbeta", c(r1$estimates$p_control$interval$lower, r1$estimates$p_control$interval$upper), qbeta(c(0.025, 0.975), a, b), 1e-8)
hist <- function(df) df$source == "historical"
conflict <- modified_dataset(ds, function(df) { df$outcome[hist(df)] <- as.integer(seq_len(sum(hist(df))) %% 10 != 0); df },
                             function(d, df) { d$historical[[1]]$x <- sum(df$outcome[hist(df)]); d })
r0 <- run_configuration(env(list(delta = 0.4), rules = rules), conflict)
nb <- run_configuration(env(method_id = "NO_BORROW"), conflict)
flag("binary conflict: weight < 1e-10", r0$borrowing$weight$value < 1e-10)
cmp("binary w = 0: posterior mean, sd, median = NO_BORROW", unlist(r0$estimates$p_control[c("mean", "sd", "median")]), unlist(nb$estimates$p_control[c("mean", "sd", "median")]), 1e-10)
cmp("binary w = 0: 95 % limits = NO_BORROW", unlist(r0$estimates$p_control$interval[c("lower", "upper")]), unlist(nb$estimates$p_control$interval[c("lower", "upper")]), 1e-8)
dc <- load_ds("synthetic_pscl_continuous_imbalanced_v1"); s0 <- 100 * dc$current$control$sd; est <- normal_estimand(0, s0)
sh <- 20 * dc$current$control$sd
far <- modified_dataset(dc, function(df) { df$outcome[hist(df)] <- df$outcome[hist(df)] + sh; df },
                        function(d, df) { d$historical[[1]]$mean <- mean(df$outcome[hist(df)]); d })
c0 <- run_configuration(env(list(), est), far); nbc <- run_configuration(env(estimand = est, method_id = "NO_BORROW"), far)
flag("continuous shifted 20 SD: weight < 1e-12", c0$borrowing$weight$value < 1e-12)
yf <- read_participant_level(far); yf <- yf$outcome[yf$source == "current" & yf$arm == "control"]
up0 <- normal_update(0, s0, mean(yf), sd(yf) / sqrt(length(yf)))
cmp("continuous w = 0: posterior = vague prior updated by the current controls", c(c0$estimates$mean_control$mean, c0$estimates$mean_control$sd), c(up0$mean, up0$sd), 1e-10)
cmp("continuous w = 0: posterior = NO_BORROW (aggregate view)", unlist(c0$estimates$mean_control[c("mean", "sd")]), unlist(nbc$estimates$mean_control[c("mean", "sd")]), 1e-8)
c1 <- run_configuration(env(list(delta = 1000 * dc$current$control$sd), est), dc)
cmp("continuous delta = 1000 SD: weight = 1", c1$borrowing$weight$value, 1, 0)
rc <- recompute_ps_prior(dc); up <- normal_update(rc$normal[1], rc$normal[2], mean(rc$yc), sd(rc$yc) / sqrt(length(rc$yc)))
cmp("continuous w = 1: posterior = PS prior updated by the current controls", c(c1$estimates$mean_control$mean, c1$estimates$mean_control$sd), c(up$mean, up$sd), 1e-10)
finish()
