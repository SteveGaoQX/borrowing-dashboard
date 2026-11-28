# Checks for pip_binary_exact() in pip_exact.R (binary). Run from the repo root:
#   Rscript codebase/methods/B12_pip/code/exact/check_pip_exact.R
# Plain R (no testthat needed); stops on the first failure.
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "pip_exact.R"))

n_ok <- 0
check <- function(desc, cond) {
  if (!isTRUE(cond)) stop("FAIL: ", desc, call. = FALSE)
  n_ok <<- n_ok + 1; cat("ok  ", desc, "\n")
}

# 1. expected values from runs/README (smoke test, exact rule)
r13 <- pip_binary_exact(13, 30, 20, 80)
r24 <- pip_binary_exact(24, 30, 20, 80)
check("13/30 vs 20/80: psi = 0", r13$psi == 0)
check("24/30 vs 20/80: psi = 0.24", isTRUE(all.equal(r24$psi, 0.24)))

# 2. independent prior-predictive pmf by numerical integration (no lbeta / closed form)
pmf_numint <- function(n, inf, weak, psi) {
  dens <- function(u) (1 - psi) * dbeta(u, inf[1], inf[2]) + psi * dbeta(u, weak[1], weak[2])
  vapply(0:n, function(k) integrate(function(u) dbinom(k, n, u) * dens(u), 0, 1,
                                    rel.tol = 1e-12)$value, numeric(1))
}
p_numint <- function(x, n, inf, weak, psi) {
  m <- pmf_numint(n, inf, weak, psi); sum(m[m <= m[x + 1] * (1 + 1e-9)])
}
inf <- c(21, 61); weak <- c(1, 1)
# (x = 25..30 with large psi are avoided here: the uniform weak component makes those pmf
#  values tie to ~1e-11 relative, finer than integrate() can resolve; the closed form orders them.)
for (case in list(c(13, 0), c(24, 0.22), c(24, 0.24), c(5, 0.1), c(20, 0.5), c(2, 0.3))) {
  a <- pip_binary_pvalue(case[1], 30, inf, weak, case[2])
  b <- p_numint(case[1], 30, inf, weak, case[2])
  check(sprintf("p-value x=%g psi=%g matches numerical integration (diff %.1e)", case[1], case[2], abs(a - b)),
        abs(a - b) < 1e-8)
}
check("24/30: p(0.22) < 0.05 <= p(0.24)",
      r24$p_curve$p_value[r24$p_curve$psi == 0.22] < 0.05 && r24$p_value_at_psi >= 0.05)

# 2b. large prior-data conflicts against exact rational arithmetic (Python fractions; Steve's review of PR 3, 2026-11-27).
#     Before the fix the comparison was made on the mixture values, where the informative part disappears next to
#     psi x the weak part: these p-values came out too large (0.0527 instead of 0.0028 in the first case) and psi too small.
for (case in list(list(100, 100, c(21, 61), c(1, 1), 0.28, 0.002772277227722772),
                  list(28, 30, c(5, 77), c(1, 1), 0.24, 0.023225806451612905),
                  list(28, 30, c(5, 77), c(1, 1), 0.52, 0.05032258064516129),
                  list(300, 300, c(22, 62), c(2, 2), 0.8, 5.2455576683496161e-05))) {
  a <- pip_binary_pvalue(case[[1]], case[[2]], case[[3]], case[[4]], case[[5]])
  check(sprintf("x=%d n=%d Beta(%g,%g) vs weak Beta(%g,%g) psi=%g: exact p %.6g (rel diff %.1e)", case[[1]], case[[2]],
                case[[3]][1], case[[3]][2], case[[4]][1], case[[4]][2], case[[5]], case[[6]], abs(a / case[[6]] - 1)),
        abs(a / case[[6]] - 1) < 1e-10)
}
check("100/100 vs 20/80: psi = 1 (no borrowing)", pip_binary_exact(100, 100, 20, 80)$psi == 1)
check("28/30 vs 4/80: psi = 0.52", isTRUE(all.equal(pip_binary_exact(28, 30, 4, 80)$psi, 0.52)))

# 3. p(psi) is non-decreasing in psi for every x (so first-pass == author's rule)
mono <- all(vapply(0:30, function(x) {
  p <- pip_binary_exact(x, 30, 20, 80)$p_curve$p_value; all(diff(p) >= -1e-12)
}, logical(1)))
check("p(psi) non-decreasing in psi for all x in 0..30", mono)

# 4. limiting cases of the posterior
full <- pip_binary_exact(13, 30, 20, 80, psi_grid = 0)
check("psi = 0: posterior is Beta(21+13, 61+17) (full fixed power prior a0 = 1)",
      abs(full$posterior_control$mean - 34 / 112) < 1e-12 &&
        abs(full$posterior_control$sd - sqrt(34 * 78 / (112^2 * 113))) < 1e-12)
none <- pip_binary_exact(24, 30, 20, 80, psi_grid = 1)
check("psi = 1: posterior is Beta(1+24, 1+6) (no borrowing)",
      abs(none$posterior_control$mean - 25 / 32) < 1e-12 &&
        abs(none$posterior_control$ci[1] - qbeta(0.025, 25, 7)) < 1e-8)

# 5. P(p_t > p_c) against Monte Carlo from the posterior mixture
set.seed(20261115)
r <- pip_binary_exact(24, 30, 20, 80, x_t = 26, n_t = 30)
pc <- r$posterior_control; S <- 4e5
comp <- sample(1:2, S, TRUE, pc$weights)
draw_c <- rbeta(S, pc$a[comp], pc$b[comp]); draw_t <- rbeta(S, 27, 5)
mc <- mean(draw_t > draw_c); mcse <- sqrt(mc * (1 - mc) / S)
check(sprintf("P(p_t > p_c) = %.5f within 3 MCSE of MC %.5f", r$prob_treat_gt_control, mc),
      abs(r$prob_treat_gt_control - mc) < 3 * mcse)
check("posterior mixture mean matches MC", abs(pc$mean - mean(draw_c)) < 3 * sd(draw_c) / sqrt(S))

# 6. invalid inputs are rejected
bad <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
check("x_c > n_c rejected", bad(pip_binary_exact(31, 30, 20, 80)))
check("non-integer count rejected", bad(pip_binary_exact(12.5, 30, 20, 80)))
check("alpha outside (0,1) rejected", bad(pip_binary_exact(13, 30, 20, 80, alpha = 1.2)))

cat(sprintf("\nall %d checks passed\n", n_ok))
