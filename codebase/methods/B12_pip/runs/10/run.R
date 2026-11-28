# B12 runs/10: the PIP conflict p-values after Steve's review of PR 3 (2026-11-27).
#   python3 codebase/methods/B12_pip/runs/10/gen_exact.py     # once: exact_p.csv.gz (rational arithmetic, ~30 s)
#   Rscript codebase/methods/B12_pip/runs/10/run.R            # ~1 minute
# (A) binary p-value of the engine (engines/R/29_engine_pip.R), of code/exact/pip_exact.R and of smoke_test.R against
#     exact rational arithmetic in 77,875 cases; the 1.0 function (kept below, only for this comparison) alongside;
# (B) the psi each of them selects; (C) whether p(psi) is monotone (binary: exact values; continuous: random settings,
#     the largest drop checked by brute-force integration); (D) the four points of Steve's review, number by number;
# (E) the engine against the MDS-1 reference answers (75 replicates).
suppressMessages(library(jsonlite))
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
root <- normalizePath(file.path(here, "..", "..", "..", "..", ".."))
eng <- new.env(); sys.source(file.path(root, "engines", "R", "00_utils.R"), envir = eng)
sys.source(file.path(root, "engines", "R", "29_engine_pip.R"), envir = eng)
ex <- new.env(); sys.source(file.path(here, "..", "..", "code", "exact", "pip_exact.R"), envir = ex)
sm_lines <- readLines(file.path(here, "..", "..", "smoke_test.R"))
sm <- new.env(); eval(parse(text = sm_lines[grep("^exact_p_binomial", sm_lines):(grep("^exact_p_normal", sm_lines) - 1)]), envir = sm)
par <- fromJSON(file.path(here, "params.json")); expd <- fromJSON(file.path(here, "expected.json"))

# PIP 1.0 (2026-11-16 to 2026-11-27), kept here only to document what changed: compares the mixture values themselves
pip_pvalue_binary_v1.0 <- function(x, n, inf, weak, psi, rel_tol = 1e-12) {
  m <- (1 - psi) * eng$pip_dbetabinom(0:n, n, inf[1], inf[2]) + psi * eng$pip_dbetabinom(0:n, n, weak[1], weak[2])
  sum(m[m <= m[x + 1] * (1 + rel_tol)])
}

## (A) binary against exact rational arithmetic ----------------------------------------------------------------------
g <- read.csv(gzfile(file.path(here, "exact_p.csv.gz")))
g$psi <- g$psi_num / g$psi_den
N <- nrow(g); p_new <- p_ex <- p_sm <- p_old <- numeric(N)
for (i in seq_len(N)) {
  x <- g$x[i]; n <- g$n[i]; inf <- c(g$inf_a[i], g$inf_b[i]); wk <- c(g$weak_a[i], g$weak_b[i]); s <- g$psi[i]
  p_new[i] <- eng$pip_pvalue_binary(x, n, inf, wk, s); p_ex[i] <- ex$pip_binary_pvalue(x, n, inf, wk, s)
  p_sm[i] <- sm$exact_p_binomial(s, x, n, inf[1], inf[2], wk[1], wk[2]); p_old[i] <- pip_pvalue_binary_v1.0(x, n, inf, wk, s)
}
tol <- par$tolerance_relative
wrong <- function(p) abs(p - g$p_exact) > tol * g$p_exact & abs(p - g$p_exact) > 1e-15
weak_lab <- sprintf("Beta(%d, %d)", g$weak_a, g$weak_b)
A <- list(cases = N,
          engine_1.1 = list(wrong = sum(wrong(p_new)), max_rel_diff = max(abs(p_new - g$p_exact) / pmax(g$p_exact, 1e-300))),
          pip_exact_R_wrong = sum(wrong(p_ex)), smoke_test_wrong = sum(wrong(p_sm)),
          three_copies_identical = identical(p_new, p_ex) && identical(p_new, p_sm),
          version_1.0 = list(wrong = sum(wrong(p_old)), too_large = sum(wrong(p_old) & p_old > g$p_exact),
                             wrong_by_weak = as.list(table(weak_lab[wrong(p_old)]))))

## (B) psi on the 0.05 grid at alpha 0.05 ------------------------------------------------------------------------------
key <- paste(g$x, g$n, g$inf_a, g$inf_b, g$weak_a, g$weak_b)
on_grid <- 20 %% g$psi_den == 0          # psi a multiple of 0.05 (the fraction is reduced: 0.1 = 1/10)
sel <- function(p) tapply(which(on_grid), key[on_grid], function(ii) {
  o <- ii[order(g$psi[ii])]; j <- which(p[o] >= 0.05); if (length(j)) g$psi[o][j[1]] else 1 })
s_exact <- sel(g$p_exact); s_new <- sel(p_new); s_old <- sel(p_old)
B <- list(configurations = length(s_exact), engine_1.1_differs = sum(s_new != s_exact),
          version_1.0_differs = sum(s_old != s_exact), version_1.0_smaller = sum(s_old < s_exact))

## (C) monotonicity of p(psi) ------------------------------------------------------------------------------------------
mono_bin <- tapply(seq_len(N), key, function(ii) { o <- ii[order(g$psi[ii])]; p <- g$p_exact[o]
  all(p[-1] >= p[-length(p)] * (1 - 1e-12) - 1e-15) })
weak_of_key <- tapply(weak_lab, key, `[`, 1)
falls_back <- tapply(seq_len(N), key, function(ii) { o <- ii[order(g$psi[ii])]; pass <- g$p_exact[o] >= 0.05
  any(pass[-length(pass)] & !pass[-1]) })
set.seed(par$continuous_monotonicity$seed)
grid <- seq(0, 1, by = 0.05); nm <- 0; nm_common <- 0; drop <- 0; worst <- NULL
for (i in seq_len(par$continuous_monotonicity$settings)) {
  common <- i <= par$continuous_monotonicity$common_centre
  inf <- c(if (common) 0 else rnorm(1, 0, 2), exp(rnorm(1, -1, 1))); weak <- c(0, exp(rnorm(1, 1, 1.5)))
  ybar <- rnorm(1, inf[1], 3 * exp(rnorm(1))); se <- exp(rnorm(1, -1.5, 0.7))
  p <- vapply(grid, function(s) eng$pip_pvalue_normal(ybar, se, inf, weak, s), 0)
  if (any(diff(p) < -1e-9)) { nm <- nm + 1; nm_common <- nm_common + common
    if (max(-diff(p)) > drop) { drop <- max(-diff(p)); worst <- list(inf = inf, weak = weak, ybar = ybar, se = se) } }
}
brute <- function(ybar, se, inf, weak, psi) {             # mass of f <= f(ybar) on a fine grid, no root finding
  s_w <- sqrt(weak[2]^2 + se^2); s_i <- sqrt(inf[2]^2 + se^2)
  f <- function(y) psi * dnorm(y, weak[1], s_w) + (1 - psi) * dnorm(y, inf[1], s_i)
  lo <- min(weak[1] - 15 * s_w, inf[1] - 15 * s_i); hi <- max(weak[1] + 15 * s_w, inf[1] + 15 * s_i)
  y <- seq(lo, hi, length.out = 4e6 + 1); fy <- f(y); sum(fy[fy <= f(ybar)]) * (y[2] - y[1])
}
pw_e <- vapply(grid, function(s) eng$pip_pvalue_normal(worst$ybar, worst$se, worst$inf, worst$weak, s), 0)
pw_b <- vapply(grid, function(s) brute(worst$ybar, worst$se, worst$inf, worst$weak, s), 0)
C <- list(binary = list(configurations = length(mono_bin), non_monotone = sum(!mono_bin),
                        non_monotone_by_weak = as.list(table(weak_of_key[!mono_bin])),
                        non_monotone_with_uniform_weak = sum(!mono_bin & weak_of_key == "Beta(1, 1)"),
                        p_falls_back_below_0.05_after_passing = sum(falls_back)),
          continuous = list(settings = par$continuous_monotonicity$settings, non_monotone = nm,
                            non_monotone_with_common_centre = nm_common, largest_drop = drop,
                            largest_drop_setting = worst, engine_p = round(pw_e, 6), brute_force_p = round(pw_b, 6),
                            engine_vs_brute_force_max_abs_diff = max(abs(pw_e - pw_b))))

## (D) Steve's four points ---------------------------------------------------------------------------------------------
pick <- function(p_fun, step, alpha = 0.05) { pp <- eng$pip_check_params(list(alpha = alpha, psi_step = step))
  eng$pip_select(vapply(pp$grid, p_fun, 0), pp$grid, alpha)$psi }
b1 <- function(s) eng$pip_pvalue_binary(100, 100, c(21, 61), c(1, 1), s)
b2 <- function(s) eng$pip_pvalue_binary(28, 30, c(5, 77), c(1, 1), s)
# continuous: vague N(0, 2^2); history n 3, mean 0, SD 2 -> informative N(0, 1); current n 100, mean 40, SD 1
cpost_prec <- 1 / 2^2 + 3 / 2^2; inf_c <- c(0, sqrt(1 / cpost_prec))
c1 <- function(s) eng$pip_pvalue_normal(40, 0.1, inf_c, c(0, 2), s)
psi_c <- pick(c1, 0.01); upd <- function(m0, s0) (m0 / s0^2 + 40 / 0.1^2) / (1 / s0^2 + 1 / 0.1^2)
w_cont <- function(weak_sd) { pr <- 1 / weak_sd^2 + 100 / 3^2; inf <- c(0, sqrt(1 / pr))
  eng$pip_post_weights(c(0.5, 0.5), c(dnorm(1, inf[1], sqrt(inf[2]^2 + 0.16), log = TRUE), dnorm(1, 0, sqrt(weak_sd^2 + 0.16), log = TRUE)))[1] }
w_bin <- function(x, inf, weak) eng$pip_post_weights(c(0.5, 0.5), c(eng$pip_ldbetabinom(x, 30, inf[1], inf[2]), eng$pip_ldbetabinom(x, 30, weak[1], weak[2])))[1]
b3 <- function(s) eng$pip_pvalue_binary(24, 30, c(21, 61), c(1, 1), s)
# continuous counterexample: history n 300, mean 0, SD 1; current mean -1, SE 0.4; weak (= vague) centre 2, SD 1 / 3 / 10;
# psi selected at alpha 0.05, step 0.01, then the posterior weight of the informative component
cex <- function(weak_sd) {
  prec <- 1 / weak_sd^2 + 300; inf <- c((2 / weak_sd^2) / prec, sqrt(1 / prec)); weak <- c(2, weak_sd)
  psi <- pick(function(s) eng$pip_pvalue_normal(-1, 0.4, inf, weak, s), 0.01)
  w <- eng$pip_post_weights(c(1 - psi, psi), c(dnorm(-1, inf[1], sqrt(inf[2]^2 + 0.16), log = TRUE), dnorm(-1, 2, sqrt(weak_sd^2 + 0.16), log = TRUE)))[1]
  list(psi = psi, informative_posterior_weight = w)
}
D <- list(
  point1_binary = list(
    case_100_of_100_vs_20_of_80 = list(p_at_0.28 = b1(0.28), p_at_0.28_v1.0 = pip_pvalue_binary_v1.0(100, 100, c(21, 61), c(1, 1), 0.28),
                                        psi = pick(b1, 0.02), psi_v1.0 = pick(function(s) pip_pvalue_binary_v1.0(100, 100, c(21, 61), c(1, 1), s), 0.02)),
    case_28_of_30_vs_4_of_80 = list(psi = pick(b2, 0.02), psi_v1.0 = pick(function(s) pip_pvalue_binary_v1.0(28, 30, c(5, 77), c(1, 1), s), 0.02))),
  point2_continuous = list(p_at_0 = c1(0), psi = psi_c, mean_control_at_psi = upd(0, 2), mean_control_full_pooling = upd(inf_c[1], inf_c[2])),
  point3_vague_prior = list(continuous_informative_posterior_weight = list(weak_sd_1 = w_cont(1), weak_sd_10 = w_cont(10), weak_sd_100 = w_cont(100)),
                            binary_15_of_30_vs_20_of_80 = sapply(list(c(2, 2), c(1, 1), c(0.5, 0.5)), function(w) w_bin(15, c(21, 61), w)),
                            binary_2_of_30_vs_4_of_80 = sapply(list(c(2, 2), c(1, 1), c(0.5, 0.5)), function(w) w_bin(2, c(5, 77), w)),
                            continuous_counterexample_weak_centre_2 = lapply(list(sd_1 = 1, sd_3 = 3, sd_10 = 10), cex)),
  point4_psi_step = sapply(c(0.02, 0.05, 0.07, 0.08), function(st) pick(b3, st)))

## (E) the engine against the MDS-1 reference answers (code/mds1_reference/M4_PIP.csv: 25 replicates x 3 settings) ----
ref <- read.csv(file.path(here, "..", "..", "code", "mds1_reference", "M4_PIP.csv"))
pp <- eng$pip_check_params(list(alpha = 0.05, psi_step = 0.02))
E <- do.call(rbind, lapply(seq_len(nrow(ref)), function(i) {
  r <- ref[i, ]; inf <- c(1 + r$r_h, 1 + r$n_h - r$r_h)
  pc <- vapply(pp$grid, function(s) eng$pip_pvalue_binary(r$r_c, r$n_c, inf, c(1, 1), s), 0)
  sl <- eng$pip_select(pc, pp$grid, 0.05); keep <- c(1 - sl$psi, sl$psi) > 0
  w <- eng$pip_post_weights(c(1 - sl$psi, sl$psi)[keep], c(eng$pip_ldbetabinom(r$r_c, r$n_c, inf[1], inf[2]), eng$pip_ldbetabinom(r$r_c, r$n_c, 1, 1))[keep])
  a <- (c(inf[1], 1) + r$r_c)[keep]; b <- (c(inf[2], 1) + r$n_c - r$r_c)[keep]
  data.frame(psi_diff = abs(sl$psi - r$psi), p_diff = abs(pc[sl$i] - r$p_selected),
             w_inf_diff = abs((if (sl$psi < 1) w[1] else 0) - r$w_inf_post), theta_diff = abs(sum(w * a / (a + b)) - r$theta_c_hat))
}))
E <- list(replicates = nrow(ref), psi_identical = sum(E$psi_diff < 1e-12), max_abs_diff_p_selected = max(E$p_diff),
          max_abs_diff_posterior_informative_weight = max(E$w_inf_diff), max_abs_diff_theta_c = max(E$theta_diff))

## checks ---------------------------------------------------------------------------------------------------------------
e <- expd; near <- function(a, b, t = 1e-9) isTRUE(abs(a - b) <= t * max(1, abs(b)))
checks <- c(
  A_engine_exact = A$engine_1.1$wrong == 0, A_pip_exact_exact = A$pip_exact_R_wrong == 0, A_smoke_exact = A$smoke_test_wrong == 0,
  A_identical = A$three_copies_identical, B_psi_exact = B$engine_1.1_differs == 0,
  C_uniform_monotone = C$binary$non_monotone_with_uniform_weak == 0,
  C_engine_vs_brute = C$continuous$engine_vs_brute_force_max_abs_diff < e$continuous_brute_force_tolerance,
  D1_p = near(D$point1_binary$case_100_of_100_vs_20_of_80$p_at_0.28, e$point1$p_at_0.28, 1e-12),
  D1_psi = D$point1_binary$case_100_of_100_vs_20_of_80$psi == e$point1$psi_100_of_100 && D$point1_binary$case_28_of_30_vs_4_of_80$psi == e$point1$psi_28_of_30,
  D2 = D$point2_continuous$psi == e$point2$psi && D$point2_continuous$p_at_0 == 0,
  D3 = all(abs(unlist(D$point3_vague_prior$continuous_informative_posterior_weight) - unlist(e$point3$continuous)) < 5e-4),
  D3_counterexample = all(vapply(D$point3_vague_prior$continuous_counterexample_weak_centre_2, `[[`, 0, "psi") == 0.05) &&
    all(abs(vapply(D$point3_vague_prior$continuous_counterexample_weak_centre_2, `[[`, 0, "informative_posterior_weight") - unlist(e$point3$counterexample)) < 5e-4),
  D4 = isTRUE(all.equal(unname(D$point4_psi_step), unlist(e$point4$psi))),
  E_mds1 = E$psi_identical == E$replicates && E$max_abs_diff_theta_c < 1e-8 && E$max_abs_diff_posterior_informative_weight < 1e-8)
res <- list(A_binary_vs_exact = A, B_psi_selection = B, C_monotonicity = C, D_steve_review = D, E_mds1_reference = E,
            checks = as.list(checks), pass = all(checks), R = R.version.string)
write_json(res, file.path(here, "actual.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
print(checks); cat(if (all(checks)) "PASS\n" else "FAIL\n")
