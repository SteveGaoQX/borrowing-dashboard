# B4 runs/4: summarise raw/*.rds (written by run.R), compare with the paper (expected.json), run the internal checks,
# and write actual.json (verdict and pass count the internal checks and every number of expected.json).   cd codebase/methods/B4_ps_sam/runs/4 && Rscript compare.R
source("sim.R")
suppressPackageStartupMessages(library(jsonlite))
exp <- fromJSON("expected.json", simplifyVector = FALSE)
GROUP <- c("noU_phi0.25" = "noU|0.25", "noU_phi1" = "noU|1", "U_phi0.25" = "U|0.25", "U_phi1" = "U|1")
NREP_PAPER <- 2000
CP_ROWS <- unlist(lapply(c("PS-CP_M", "PS-CP_W"), function(m) paste0(m, " [", CP_PRIORS, "]")))
ALL_METHODS <- c(setdiff(METHODS, c("PS-CP_M", "PS-CP_W")), CP_ROWS)
paper_name <- function(m) sub(" \\[.*\\]$", "", m)
# main runs (every method) + the PS-CP runs (both readings of the tau prior, same simulated data)
load_raw <- function(kind, what) {
  a <- readRDS(file.path("raw", paste0(kind, "_", what, ".rds"))); a <- a[!grepl("^PS-CP", a$method), ]
  b <- readRDS(file.path("raw", paste0("cp_", kind, "_", what, ".rds")))
  rbind(a, b[, names(a)])
}

# ------------------------------------------------------------------ cutoffs (Table A1)
cal <- list(); boot_se <- function(x, B = 2000) { set.seed(5); sd(replicate(B, cut_of(sample(x, replace = TRUE)))) }
cut_of <- function(x) sort(x)[ceiling(0.95 * length(x))]        # P(stat > C) = 5% of the replicates
for (ep in c("binary", "normal")) {
  x <- load_raw("calib", ep)
  for (m in unique(x$method)) {
    s <- x$stat[x$method == m]; C <- cut_of(s); se <- boot_se(s)
    pc <- if (!is.null(exp$table_A1[[paper_name(m)]])) exp$table_A1[[paper_name(m)]][[ep]] else NA
    se_p <- se * sqrt(length(s) / NREP_PAPER)                     # the paper's MC error if it calibrated on 2000 runs
    cal[[length(cal) + 1]] <- data.frame(endpoint = ep, method = m, n = length(s), C = C, se = se, paper = pc,
      diff = C - pc, z = (C - pc) / sqrt(se^2 + se_p^2), typeI_at_paper_C = mean(s > pc), ess = mean(x$ess[x$method == m]))
  }
}
cal <- do.call(rbind, cal)
Cour <- function(ep, m) cal$C[cal$endpoint == ep & cal$method == m]
Cpap <- function(ep, m) exp$table_A1[[paper_name(m)]][[ep]]

# ------------------------------------------------------------------ scenario results
rows <- list()
for (S in names(SCENARIOS)) {
  sc <- SCENARIOS[[S]]; ep <- sc$endpoint
  lam <- if (sc$alt) SETTINGS[[ep]]$lambda_alt else 0; truth <- true_diff(ep, lam)
  x <- load_raw("scen", S)
  for (g in names(GROUP)) {
    gm <- strsplit(GROUP[[g]], "|", fixed = TRUE)[[1]]
    for (m in c(ALL_METHODS, "No-borrow (n_t = 100)")) {
      sel <- x$method == m & x$phi == as.numeric(gm[2]) & (x$ps_model == gm[1] | x$ps_model == "none")
      y <- x[sel, ]; n <- nrow(y); e <- y$diff - truth
      Cm <- if (m == "No-borrow (n_t = 100)") Cour(ep, "No-borrow (n_t = 100)") else Cour(ep, m)
      Cp <- if (m == "No-borrow (n_t = 100)") Cpap(ep, "No-borrow") else Cpap(ep, m)
      r_our <- mean(y$stat > Cm); r_pap <- mean(y$stat > Cp)
      rows[[length(rows) + 1]] <- data.frame(scenario = S, group = g, method = m, n = n, truth = truth,
        reject = r_our, reject_se = sqrt(r_our * (1 - r_our) / n), reject_paperC = r_pap,
        bias = mean(e), bias_se = sd(e) / sqrt(n), mse = mean(e^2), mse_se = sd(e^2) / sqrt(n),
        epss = mean(y$ess), epss_se = sd(y$ess) / sqrt(n),
        w_prior = mean(y$w_prior), w_prior_se = sd(y$w_prior) / sqrt(n), w_post = mean(y$w_post), w_post_se = sd(y$w_post) / sqrt(n),
        n_hist = mean(y$n_hist))
    }
  }
}
res <- do.call(rbind, rows)

# ------------------------------------------------------------------ comparison with the figures
# z = (ours - paper) / combined SE; the paper's SE is taken equal to ours for bias, MSE, EPSS and weights (same
# design, 2000 runs) and binomial at the paper's value for type I error / power. "agrees" = |z| <= 3.
# The paper's bias panels carry the opposite sign of the bias of theta_t - theta_c (see the sign check below), so the
# comparison uses -bias ("bias_flipped").
cmp <- list()
# plus the reading error of a bar: the largest residual of a fitted tick set (expected.json "how_read"), 0.02 for EPSS
# and 1e-4 for the other panels
READ_SD <- c(epss = 0.02)
zrow <- function(S, g, m, k, pv, ours, se, sep) {
  rd <- if (k %in% names(READ_SD)) READ_SD[[k]] else 1e-4
  data.frame(scenario = S, group = g, method = m, metric = k, paper = pv, ours = ours, z = (ours - pv) / sqrt(se^2 + sep^2 + rd^2))
}
for (S in names(SCENARIOS)) for (g in names(GROUP)) for (m in ALL_METHODS) {
  r <- res[res$scenario == S & res$group == g & res$method == m, ]; pm <- paper_name(m); f <- exp$figures[[S]]
  sc <- function(se) se * sqrt(r$n / NREP_PAPER)
  pr <- f$reject[[g]][[pm]]; sep <- sqrt(pr * (1 - pr) / NREP_PAPER)
  cmp[[length(cmp) + 1]] <- zrow(S, g, m, "reject (our C)", pr, r$reject, r$reject_se, sep)
  cmp[[length(cmp) + 1]] <- zrow(S, g, m, "reject (Table A1 C)", pr, r$reject_paperC, sqrt(r$reject_paperC * (1 - r$reject_paperC) / r$n), sep)
  cmp[[length(cmp) + 1]] <- zrow(S, g, m, "bias_flipped", f$bias[[g]][[pm]], -r$bias, r$bias_se, sc(r$bias_se))
  cmp[[length(cmp) + 1]] <- zrow(S, g, m, "mse", f$mse[[g]][[pm]], r$mse, r$mse_se, sc(r$mse_se))
  cmp[[length(cmp) + 1]] <- zrow(S, g, m, "epss", f$epss[[g]][[pm]], r$epss, r$epss_se, sc(r$epss_se))
  if (m %in% c("SAM prior", "PS-SAM_M", "PS-SAM_W")) {
    cmp[[length(cmp) + 1]] <- zrow(S, g, m, "figA1 shown vs posterior w", exp$figure_A1$shown[[S]][[g]][[m]], r$w_post, r$w_post_se, sc(r$w_post_se))
    cmp[[length(cmp) + 1]] <- zrow(S, g, m, "figA1 underneath vs prior w", exp$figure_A1$drawn_underneath[[S]][[g]][[m]], r$w_prior, r$w_prior_se, sc(r$w_prior_se))
  }
}
cmp <- do.call(rbind, cmp); cmp$agrees <- abs(cmp$z) <= 3
agree_tab <- aggregate(agrees ~ method + metric, cmp, function(a) sprintf("%d/%d", sum(a), length(a)))
# sign check: among the bars whose bias the paper and we both put more than 3 MC SEs from 0, how many have opposite signs
sg <- merge(cmp[cmp$metric == "bias_flipped", ], res[, c("scenario", "group", "method", "bias", "bias_se")])
big <- abs(sg$bias) > 3 * sg$bias_se & abs(sg$paper) > 3 * sg$bias_se
sign_check <- list(bars = sum(big), opposite_sign = sum(sign(sg$paper[big]) == -sign(sg$bias[big])))
# Figure A1 draws the same numbers in all four panels: which of our scenarios do they match?
a1 <- list()
for (S in names(SCENARIOS)) {
  zz <- c()
  for (g in names(GROUP)) for (m in c("SAM prior", "PS-SAM_M", "PS-SAM_W")) {
    r <- res[res$scenario == S & res$group == g & res$method == m, ]; k <- sqrt(1 + r$n / NREP_PAPER)
    zz <- c(zz, (r$w_post - exp$figure_A1$shown$S1[[g]][[m]]) / (r$w_post_se * k),
                (r$w_prior - exp$figure_A1$drawn_underneath$S1[[g]][[m]]) / (r$w_prior_se * k))
  }
  a1[[S]] <- list(bars = length(zz), within_3_se = sum(abs(zz) <= 3), max_abs_z = max(abs(zz)))
}
# No-borrow MSE with 200 vs 100 treated patients
nb <- res[res$method %in% c("No-borrow", "No-borrow (n_t = 100)"), c("scenario", "group", "method", "mse", "mse_se", "reject")]

# ------------------------------------------------------------------ internal checks of the simulation code
checks <- list(); chk <- function(name, ours, ref, tol) {
  d <- max(abs(unlist(ours) - unlist(ref))); checks[[length(checks) + 1]] <<- list(check = name, ours = unname(unlist(ours)),
    reference = unname(unlist(ref)), max_abs_diff = d, tolerance = tol, pass = is.finite(d) && d <= tol) }
set.seed(424242); d <- gen_data("binary", "S1", 1, 0)
dat <- data.frame(G = rep(1:0, c(100, 300)), A = 0L, Y = c(d$yc, d$yh), rbind(d$Xc, d$Xh))
pk <- suppressMessages(PS_prior(formula = "G ~ X1 + X2 + X3", data = dat, outcome = "Y", study = "G", treat = "A",
                                ps.method = "Weighting", trim = SETTINGS$trim))
wt <- ps_weight(d, c("X1", "X2", "X3")); p1 <- pi1_binary(wt$y, wt$w)
chk("IPTW prior = SAMprior::PS_prior (Weighting) plus the paper's Beta(1, 1)", p1[2:3, 1], pk[2:3, 1] + 1, 1e-10)
dn <- { set.seed(424243); gen_data("normal", "S3", 1, 0) }
datn <- data.frame(G = rep(1:0, c(100, 300)), A = 0L, Y = c(dn$yc, dn$yh), rbind(dn$Xc, dn$Xh))
pkn <- suppressMessages(PS_prior(formula = "G ~ X1 + X2 + X3", data = datn, outcome = "Y", study = "G", treat = "A",
                                 ps.method = "Weighting", trim = SETTINGS$trim))
wtn <- ps_weight(dn, c("X1", "X2", "X3")); p1n <- pi1_normal(wtn$y, wtn$w)
chk("IPTW normal prior = SAMprior::PS_prior (Weighting): mean, sd, sigma", c(p1n[2:3, 1], RBesT::sigma(p1n)),
    c(pkn[2:3, 1], RBesT::sigma(pkn)), 1e-10)
mt <- ps_match(d, c("X1", "X2", "X3"))
ref_m <- local({ e <- glm(G ~ X1 + X2 + X3, binomial(), data = dat)$linear.predictors
  m <- MatchIt::matchit(G ~ X1 + X2 + X3, data = dat, distance = e, ratio = 2, caliper = 0.2); sum(m$weights[dat$G == 0] > 0) })
chk("matched historical controls = MatchIt with the logit PS given as the distance", mt$n, ref_m, 0)
th <- summary(p1)["mean"]; z <- sum(d$yc); n <- 100; dl <- SETTINGS$binary$delta
R <- max(dbinom(z, n, min(th + dl, 0.99)), dbinom(z, n, max(th - dl, 0.01))) / dbinom(z, n, th)
chk("SAM weight = closed-form LRT 1 / (1 + R)", sam_w(p1, d$yc, dl), 1 / (1 + R), 1e-12)
post <- postmix(suppressMessages(SAM_prior(p1, pi0(p1), weight = sam_w(p1, d$yc, dl))), n = 100, r = z)
pt <- mixbeta(c(1, 1 + sum(d$yt), 1 + 200 - sum(d$yt)))
chk("binary P(theta_t > theta_c) = RBesT::pmixdiff", summ_binary(post, d$yt)[["stat"]], pmixdiff(pt, post, 0, lower.tail = FALSE), 1e-6)
p0n <- pi0(p1n); pn <- postmix(p0n, m = mean(dn$yc), se = sd(dn$yc) / 10)
chk("normal No-borrow ESS = 100 + s_c^2 / s_h^2 (unit-information prior)", summ_normal(pn, dn$yt, sd(dn$yc))[["ess"]],
    100 + sd(dn$yc)^2 / RBesT::sigma(p1n)^2, 1e-6)
gb <- list(eta = THETA_GRID$eta, mass = { q <- dbeta(THETA_GRID$theta, 41, 61) * THETA_GRID$theta * (1 - THETA_GRID$theta); q / sum(q) })
chk("grid ELIR ESS (PS-CP binary) = RBesT ELIR for Beta(41, 61)", elir_grid(gb), RBesT::ess(mixbeta(c(1, 41, 61)), "elir"), 1e-3)
for (pr_name in CP_PRIORS) {
  P <- CP_POINTS[[pr_name]]
  cpn <- cp_normal(p1n, dn$yc, P)
  bf <- local({   # brute force: posterior of theta on a fine grid, prior = mixture over the V points of N(m, v + V)
    tg <- seq(mean(dn$yc) - 6, mean(dn$yc) + 6, length.out = 20001); m <- p1n[2, 1]; v <- p1n[3, 1]^2
    pr <- rowSums(sapply(seq_along(P$ev), function(k) P$wt[k] * dnorm(tg, m, sqrt(v + P$ev[k]))))
    po <- pr * dnorm(mean(dn$yc), tg, sd(dn$yc) / 10); po <- po / sum(po)
    c(sum(po * tg), sum(po * pnorm((mean(dn$yt) - tg) / (sd(dn$yt) / sqrt(200))))) })
  chk(paste0("PS-CP [", pr_name, "] normal: posterior mean and P(theta_t > theta_c) = grid integration"),
      c(summary(cpn)["mean"], summ_normal(cpn, dn$yt, 1)[["stat"]]), bf, 1e-6)
  cpb <- cp_binary(p1, d$yc, P)
  bfb <- local({  # brute force on a grid in theta (0, 1), prior on the logit scale moved to theta with its Jacobian
    tg <- seq(1e-4, 1 - 1e-4, length.out = 40001); a <- p1[2, 1]; b <- p1[3, 1]; m <- digamma(a) - digamma(b); v <- trigamma(a) + trigamma(b)
    pr <- rowSums(sapply(seq_along(P$ev), function(k) P$wt[k] * dnorm(qlogis(tg), m, sqrt(v + P$ev[k])))) / (tg * (1 - tg))
    po <- pr * dbinom(z, 100, tg); po <- po / sum(po); sum(po * tg) })
  chk(paste0("PS-CP [", pr_name, "] binary: posterior mean = grid integration on the theta scale"), sum(cpb$mass * plogis(cpb$eta)), bfb, 1e-6)
}
# the merged V points (sim.R) against plain sums over every V point, both readings, both endpoints, 3 datasets each
cpn_ref <- function(p1, yc, pts) { m <- p1[2, 1]; v <- p1[3, 1]^2; s <- sd(yc); se2 <- s^2 / length(yc); yb <- mean(yc)
  pv <- v + pts$ev; lw <- log(pts$wt) + dnorm(yb, m, sqrt(pv + se2), log = TRUE); w <- exp(lw - max(lw)); w <- w / sum(w)
  postv <- 1 / (1 / pv + 1 / se2); postm <- postv * (m / pv + yb / se2); k <- which(w > 1e-12)
  do.call(mixnorm, c(lapply(k, function(j) c(w[j] / sum(w[k]), postm[j], sqrt(postv[j]))), list(sigma = s))) }
cpb_ref <- function(p1, yc, pts) { a <- p1[2, 1]; b <- p1[3, 1]; m <- digamma(a) - digamma(b); v <- trigamma(a) + trigamma(b)
  ll <- dbinom(sum(yc), length(yc), THETA_GRID$theta, log = TRUE); win <- which(ll > max(ll) - 40)
  win <- seq(max(1, min(win) - 1), min(length(ll), max(win) + 1)); eta <- THETA_GRID$eta[win]
  lp <- outer(eta, pts$ev, function(e, V) dnorm(e, m, sqrt(v + V), log = TRUE)) + rep(log(pts$wt), each = length(eta))
  mx <- apply(lp, 1, max); lpost <- mx + log(rowSums(exp(lp - mx))) + ll[win]; post <- exp(lpost - max(lpost))
  list(kind = "grid", eta = eta, mass = post / sum(post)) }
for (sd0 in 1:3) for (pr_name in CP_PRIORS) {
  P <- CP_POINTS[[pr_name]]
  set.seed(14e6 + sd0); dd <- gen_data("normal", "S4", 0.25, 1); ww <- ps_weight(dd, c("X1", "X2", "X3")); q1 <- pi1_normal(ww$y, ww$w)
  set.seed(11e6 + sd0); db <- gen_data("binary", "S1", 1, 0); wb <- ps_weight(db, c("X1", "X2")); q1b <- pi1_binary(wb$y, wb$w)
  chk(sprintf("PS-CP [%s] merged V points = every V point (normal, data %d): stat, diff, ESS", pr_name, sd0),
      summ_normal(cp_normal(q1, dd$yc, P), dd$yt, sd(dd$yc)), summ_normal(cpn_ref(q1, dd$yc, P), dd$yt, sd(dd$yc)), 1e-5)
  chk(sprintf("PS-CP [%s] merged V points = every V point (binary, data %d): stat, diff, ESS", pr_name, sd0),
      summ_binary(cp_binary(q1b, db$yc, P), db$yt), summ_binary(cpb_ref(q1b, db$yc, P), db$yt), 1e-5)
}
mx3 <- mixnorm(c(.5, 0, .3), c(.3, .4, .25), c(.2, -.2, .5), sigma = 3)
chk("grid ELIR ESS of a normal mixture (used above 3 components) = RBesT ELIR", elir_normal_grid(mx3, 3), RBesT::ess(mx3, "elir", sigma = 3), 1e-3)
# the committed code reproduces the raw files: replicates 1 and 2 of every cell rerun and compared
for (f in c("calib_binary", "calib_normal", paste0("scen_", names(SCENARIOS)))) for (pre in c("", "cp_")) {
  x <- readRDS(file.path("raw", paste0(pre, f, ".rds"))); if (pre == "") x <- x[!grepl("^PS-CP", x$method), ]
  part <- if (pre == "cp_") "cp" else "main"
  if (startsWith(f, "calib")) {
    ep <- sub("calib_", "", f); cells <- list(list(ep, if (ep == "binary") "S1" else "S3", 0, 0, c(binary = 1e6, normal = 2e6)[[ep]], list(noU = c("X1", "X2", "X3"))))
  } else {
    S <- sub("scen_", "", f); sc <- SCENARIOS[[S]]; lam <- if (sc$alt) SETTINGS[[sc$endpoint]]$lambda_alt else 0
    base <- c(S1 = 11e6, S2 = 12e6, S3 = 13e6, S4 = 14e6)[[S]]; mods <- list(noU = c("X1", "X2", "X3"), U = c("X1", "X2"))
    cells <- list(list(sc$endpoint, sc$hist, 0.25, lam, base, mods), list(sc$endpoint, sc$hist, 1, lam, base + 5e5, mods))
  }
  dmax <- 0
  for (cl in cells) for (r in 1:2) {
    set.seed(cl[[5]] + r); y <- suppressMessages(suppressWarnings(one_rep(cl[[1]], cl[[2]], cl[[3]], cl[[4]], cl[[6]], part)))
    z <- x[x$rep == r & x$phi == cl[[3]], ]
    stopifnot(identical(y$method, z$method), identical(y$ps_model, z$ps_model))
    num <- c("stat", "diff", "ess", "w_prior", "w_post", "n_hist")
    dmax <- max(dmax, max(abs(as.matrix(y[, num]) - as.matrix(z[, num])), na.rm = TRUE))
  }
  chk(sprintf("rerun of replicates 1-2 reproduces raw/%s%s.rds", pre, f), dmax, 0, 1e-9)
}
# the V grid reproduces the prior: P(V <= 1) for both readings against the closed form
chk("PS-CP V grid: P(V < 1) printed = P(log tau > 0) = 1; variance_ig = P(Gamma(0.01, rate 0.01) > 1)",
    c(sum(CP_POINTS$printed$wt[CP_POINTS$printed$ev < 1]), sum(CP_POINTS$variance_ig$wt[CP_POINTS$variance_ig$ev < 1])),
    c(1, pgamma(1, 0.01, rate = 0.01, lower.tail = FALSE)), 1e-12)
chk("true risk difference (numerical integration) = Monte Carlo over 4e6 patients", true_diff("binary", 0.9),
    { set.seed(9); X <- gen_x(4e6, .5, 0, .5); l <- SETTINGS$binary$beta[1] + X %*% SETTINGS$binary$beta[2:4]; mean(plogis(l + .9)) - mean(plogis(l)) }, 1e-3)

ok <- all(vapply(checks, `[[`, TRUE, "pass"))

# ------------------------------------------------------------------ verdict: every number of expected.json
# Each criterion: |z| <= 3 for every number of that group (Table A1 cutoffs by endpoint; each figure metric, the six
# methods other than PS-CP and the PS-CP rows, both readings, separately). pass = the internal checks pass and every
# criterion passes.
crit <- function(label, z) { z <- z[is.finite(z)]; k <- sum(abs(z) <= 3)
  list(criterion = label, agree = sprintf("%d/%d", k, length(z)), max_abs_z = round(max(abs(z)), 2), pass = k == length(z)) }
paper_checks <- list()
for (ep in c("binary", "normal")) { cc <- cal[cal$endpoint == ep & !is.na(cal$paper), ]
  paper_checks[[length(paper_checks) + 1]] <- crit(sprintf("Table A1 cutoffs, %s, all methods: |z| <= 3", ep), cc$z) }
is_cp <- grepl("^PS-CP", cmp$method)
for (k in unique(cmp$metric)) for (cp_part in c(FALSE, TRUE)) { sel <- cmp$metric == k & is_cp == cp_part
  if (any(sel)) paper_checks[[length(paper_checks) + 1]] <- crit(sprintf("%s, %s: |z| <= 3 for every bar", k,
    if (cp_part) "PS-CP_M and PS-CP_W, both readings of the tau prior" else if (grepl("^figA1", k)) "SAM prior, PS-SAM_M, PS-SAM_W, every scenario"
    else "the six methods other than PS-CP"), cmp$z[sel]) }
pc_ok <- vapply(paper_checks, `[[`, TRUE, "pass")
all_ok <- ok && all(pc_ok)
verdict <- if (all_ok) "reproduced" else if (any(pc_ok) || ok) "partially reproduced" else "not reproduced"
versions <- list(R = R.version.string, SAMprior = as.character(packageVersion("SAMprior")), RBesT = as.character(packageVersion("RBesT")),
                 MatchIt = as.character(packageVersion("MatchIt")))
write_json(list(versions = versions, verdict = verdict, pass = all_ok, n_criteria = length(checks) + length(paper_checks),
                n_criteria_passed = sum(vapply(checks, `[[`, TRUE, "pass")) + sum(pc_ok),
                paper_checks = paper_checks, n_internal_checks = length(checks),
                n_internal_pass = sum(vapply(checks, `[[`, TRUE, "pass")), internal_checks_pass = ok, checks = checks, cutoffs = cal, agreement = agree_tab, bias_sign_check = sign_check, no_borrow_arm_size = nb,
                figure_A1_matches = a1,
                results = res, comparison = cmp),
           "actual.json", auto_unbox = TRUE, digits = 6, pretty = TRUE, na = "null")
cat(sprintf("internal checks: %d/%d pass\n", sum(vapply(checks, `[[`, TRUE, "pass")), length(checks)))
for (c in checks) if (!c$pass) cat("  FAIL:", c$check, c$max_abs_diff, "\n")
print(cal[, c("endpoint", "method", "C", "se", "paper", "diff", "z", "typeI_at_paper_C", "ess")], digits = 4, row.names = FALSE)
print(agree_tab, row.names = FALSE)
for (S in names(a1)) cat("figure A1 vs our", S, ":", a1[[S]]$within_3_se, "of", a1[[S]]$bars, "within 3 SE\n")
cat("bias sign check:", sign_check$opposite_sign, "of", sign_check$bars, "clearly non-zero bars have the opposite sign\n")
for (p in paper_checks) cat(sprintf("%-4s %s: %s (max |z| %.2f)\n", if (p$pass) "ok" else "MISS", p$criterion, p$agree, p$max_abs_z))
cat(sprintf("B4 runs/4: internal checks %s; paper criteria %d/%d -> %s\n", if (ok) "pass" else "FAIL", sum(pc_ok), length(pc_ok), toupper(verdict)))
if (!all_ok) quit(status = 1)
