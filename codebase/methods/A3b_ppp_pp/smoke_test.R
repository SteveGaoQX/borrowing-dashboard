source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A3b — prior-predictive-p-value power prior (PDCCPP), Nikolakopoulos, van der Tweel & Roes (2018).
# No package exists and the authors' R code (Biometrics Supplementary Material) has not been retrieved, so the code run
# here is the IN-HOUSE, UNVALIDATED reference_impl.R written from the paper (normal endpoint, known variance — the only
# setting the paper defines; there is no binary example because the paper does not define the binary rule).
#
# Checks (all inputs are from the paper unless marked "tiny"):
#  1. closed form eq. (9) == numerical solution of eq. (4)/(8) on a grid of observed means (tiny; tol 1e-8)
#  2. z_{1-c/2} = 1 reproduces Gravestock & Held's EB estimate (the paper's own remark after eq. 9): compared with
#     StudyPrior::normal.PP.EB (author's code for A3a) on a conflict example (tiny; tol 1e-4, L-BFGS-B tolerance)
#  3. section 7 / Table 1 (two-group, sigma = 1, s2 = 2, n0 = 21, delta0 = 0.76, delta_hat = 0.58, eta = 0.975):
#     gamma_hat = 0.557 (z = 0.385) and 0.992 (z = 0.475); posterior means 0.619 and 0.640; z^m = 1.63 and
#     alpha(gamma = 1) = 0.255. The text says 41 per group; we run n1 = 42 (gated) and report n1 = 41 alongside.
#  4. section 6 (one-sample, s2 = 1, n0 = 5, n1 = 50, mu0 = 0.4, eta = 0.95): the three rules calibrated to alpha = 0.065
#     (PDCCPP z = 0.326, PTtP z* = 0.397, fixed gamma = 0.647).
#  Reported, not gated: Table 1 credible intervals and P(delta > 0), and Table 1 alpha_d (0.035, 0.040).

row_id <- "A3b"; chosen <- "in-house codebase/methods/A3b_ppp_pp/reference_impl.R (unvalidated)"
set.seed(20261019)
res <- tryCatch({
  source(file.path(SMOKE_DIR, "reference_impl.R"))
  # 1. closed form vs numeric (tiny: one-sample, s2 = 1, n0 = 10, n1 = 50, mu0 = 0.4, z = 0.5)
  xg <- seq(-0.6, 1.4, by = 0.01)
  d_cf <- vapply(xg, pdccpp_gamma, numeric(1), mu0 = 0.4, s2 = 1, n0 = 10, n1 = 50, z = 0.5)
  d_nu <- vapply(xg, pdccpp_gamma_numeric, numeric(1), mu0 = 0.4, s2 = 1, n0 = 10, n1 = 50, z = 0.5)
  chk1 <- max(abs(d_cf - d_nu))

  # 2. z = 1 vs StudyPrior::normal.PP.EB (tiny conflict example: xbar = 0.0, mu0 = 0.4, n0 = 10, n1 = 50, s2 = 1)
  g_z1 <- pdccpp_gamma(0.0, 0.4, 1, 10, 50, z = 1)
  g_sp <- NA_real_; sp_note <- "StudyPrior not installed"
  if (requireNamespace("StudyPrior", quietly = TRUE)) {
    fsp <- suppressMessages(StudyPrior::normal.PP.EB(x = 0.4, sd = sqrt(1 / 10), X = 0.0, SD = sqrt(1 / 50)))
    g_sp <- attr(fsp, "parameters")$d; sp_note <- paste("StudyPrior", packageVersion("StudyPrior"))
  }
  chk2 <- abs(g_z1 - g_sp)

  # 3. Table 1 (two-group)
  t1 <- function(n1) {
    g1 <- pdccpp_gamma(0.58, 0.76, 2, 21, n1, z = 0.385); g2 <- pdccpp_gamma(0.58, 0.76, 2, 21, n1, z = 0.475)
    p1 <- pdccpp_posterior(0.58, 0.76, 2, 21, n1, g1); p2 <- pdccpp_posterior(0.58, 0.76, 2, 21, n1, g2)
    p0 <- pdccpp_posterior(0.58, 0.76, 2, 21, n1, 0); pf <- pdccpp_posterior(0.58, 0.76, 2, 21, n1, 1)
    cvb <- (qnorm(0.975) * sqrt(2) * sqrt(21 + n1) - 21 * 0.76) / n1
    zm <- (0.76 - cvb) / sqrt(2 / 21 + 2 / n1)
    ci <- function(p, v) round(p$mean + c(-1, 1) * qnorm(0.975) * sqrt(v), 3)
    list(gamma = c(z0.385 = g1, z0.475 = g2), post_mean = c(z0.385 = p1$mean, z0.475 = p2$mean, none = p0$mean, full = pf$mean),
         z_m = zm, alpha_gamma1 = typeI_fixed_gamma(1, 0.76, 2, 21, n1, 0.975),
         pr_delta_gt0_var2 = c(z0.385 = pnorm(0, p1$mean, sqrt(p1$var), lower.tail = FALSE), none = pnorm(0, p0$mean, sqrt(p0$var), lower.tail = FALSE)),
         ci95_var2_eq12 = list(z0.385 = ci(p1, p1$var), none = ci(p0, p0$var), full = ci(pf, pf$var)),
         ci95_var1 = list(z0.385 = ci(p1, p1$var / 2), z0.475 = ci(p2, p2$var / 2), none = ci(p0, p0$var / 2), full = ci(pf, pf$var / 2)))
  }
  T42 <- t1(42); T41 <- t1(41)
  alpha_d <- c(z0.385 = typeI_rule(pdccpp_gamma, 0.76, 2, 21, 42, 0.975, 0.385, n_grid = 200001),
               z0.475 = typeI_rule(pdccpp_gamma, 0.76, 2, 21, 42, 0.975, 0.475, n_grid = 200001))
  chk3 <- c(gamma_0.385 = abs(T42$gamma[["z0.385"]] - 0.557), gamma_0.475 = abs(T42$gamma[["z0.475"]] - 0.992),
            mean_0.385 = abs(T42$post_mean[["z0.385"]] - 0.619), mean_0.475 = abs(T42$post_mean[["z0.475"]] - 0.640),
            z_m = abs(T42$z_m - 1.63), alpha_gamma1 = abs(T42$alpha_gamma1 - 0.255))

  # 4. section 6 calibration (one-sample)
  a_pd <- typeI_rule(pdccpp_gamma, 0.4, 1, 5, 50, 0.95, 0.326)
  a_pt <- typeI_rule(pttp_gamma, 0.4, 1, 5, 50, 0.95, 0.397)
  a_fx <- typeI_fixed_gamma(0.647, 0.4, 1, 5, 50, 0.95)
  chk4 <- c(pdccpp = abs(a_pd - 0.065), pttp = abs(a_pt - 0.065), fixed = abs(a_fx - 0.065))

  # tolerances: 1e-8 (check 1), 1e-4 (check 2), 0.0005 for 3-decimal paper values, 0.005 for 2-decimal (z_m = 1.63),
  # 0.001 for the section-6 alphas (the paper's z values are themselves rounded to 3 decimals).
  ok <- chk1 < 1e-8 && (is.na(chk2) || chk2 < 1e-4) &&   # check 2 is skipped (NA) where StudyPrior is not installed
    all(chk3[c("gamma_0.385", "gamma_0.475", "mean_0.385", "mean_0.475", "alpha_gamma1")] <= 0.0005) && chk3[["z_m"]] <= 0.005 &&
    all(chk4 <= 0.001)
  list(ok = ok, chk1 = chk1, chk2 = chk2, chk3 = chk3, chk4 = chk4, g_z1 = g_z1, g_sp = g_sp, sp_note = sp_note,
       T42 = T42, T41 = T41, alpha_d = alpha_d, a = c(pdccpp = a_pd, pttp = a_pt, fixed = a_fx))
}, error = function(e) list(ok = NA, err = conditionMessage(e)))

if (is.na(res$ok)) {
  smoke_write(row_id, chosen, "StudyPrior", "failed", "smoke test errored", error = res$err)
} else {
  nums <- list(
    check1_closed_form_vs_numeric_maxdiff = res$chk1,
    check2_z1_gamma_reference = res$g_z1, check2_z1_gamma_StudyPrior_normal_PP_EB = res$g_sp, check2_source = res$sp_note,
    table1_n1_42 = res$T42, table1_n1_41_for_comparison = res$T41,
    table1_alpha_d_numeric_n1_42 = as.list(res$alpha_d), table1_alpha_d_paper = list(z0.385 = 0.035, z0.475 = 0.040),
    section6_alpha = as.list(res$a), section6_alpha_paper = 0.065,
    abs_differences = list(check3 = as.list(res$chk3), check4 = as.list(res$chk4)),
    note = paste("package field is StudyPrior only because normal.PP.EB is the cross-check in check 2; the chosen code is in-house.",
                 "Binary endpoint not run: the paper does not define PDCCPP for binary data."))
  smoke_write(row_id, chosen, "StudyPrior", if (res$ok) "ok" else "failed",
              sprintf("in-house PDCCPP: Table 1 gamma_hat %.3f / %.3f (paper 0.557 / 0.992, n1 = 42); section-6 alphas %.4f / %.4f / %.4f (paper 0.065); z=1 equals normal.PP.EB to %.1e",
                      res$T42$gamma[[1]], res$T42$gamma[[2]], res$a[[1]], res$a[[2]], res$a[[3]], res$chk2),
              numbers = nums, error = if (res$ok) NULL else "a check exceeded its tolerance")
}
