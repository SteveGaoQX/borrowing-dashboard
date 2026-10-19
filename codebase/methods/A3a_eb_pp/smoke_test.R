source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A3a — empirical-Bayes power prior (Gravestock & Held 2017; multi-study 2019), binary endpoint.
# Chosen code: StudyPrior::binom.PP.EB (author's package, GitHub igrave/StudyPrior 0.0.16, snapshot in codebase/packages/StudyPrior).
# delta_hat = argmax_d BetaBinomial(X | N, a + d*x0, b + d*(n0 - x0)): the weight whose prior predictive gives the observed
# current control count the highest probability. StudyPrior maximises it with BB::spg started at 0.005.
#
# Checks run here:
#  1. tiny example: historical 20/80, current control 13/30, treatment 18/30, Beta(1,1) initial priors;
#     delta_hat from StudyPrior vs an independent 1-D optimize() of the same closed-form marginal (written below).
#  2. the two worked examples in Gravestock & Held 2017 section 3 (Table 1 data; paper reports delta_hat = 0.44 for all-cause
#     mortality 49/193 -> 61/302, and delta_hat = 1 for clinical cure 62/91 -> 111/171). Paper values have 2 decimals.
#  3. binom.PP.EB.Sep with one historical study must equal binom.PP.EB (H = 1 special case).
#  4. multi-study example of Gravestock & Held 2019 (arXiv 1708.08239, section 3, Table 1; current Ramirez 2013 control
#     arm): cure 18/34 with Kollef 50/88, Freire 47/67, Shorr 70/111 -> Sep (1.00, 0.12, 0.51), Comb (1.00, 0.00, 0.00),
#     Pool 0.25; mortality 7/34 with Kollef 13/88, Freire 15/122 -> table rows Kollef (Sep 0.22, Comb 0.00) and
#     Freire (Sep 1.00, Comb 1.00), Pool 0.21. Comb = binom.PP.EB (joint), Sep = binom.PP.EB.Sep; Pool (one common
#     delta) has no StudyPrior function, so it is computed below; Comb is also re-derived by a multistart L-BFGS-B.
#     Cure is gated by study; mortality is gated on the values ignoring study labels and the label order is reported
#     (see README: our computation gives the table's mortality values with the two rows swapped).

row_id <- "A3a"; chosen <- "StudyPrior::binom.PP.EB"
set.seed(20261019)
res <- tryCatch({
  suppressPackageStartupMessages(library(StudyPrior))
  lmarg <- function(d, x0, n0, X, N, a = 1, b = 1)
    lchoose(N, X) + lbeta(a + d * x0 + X, b + d * (n0 - x0) + N - X) - lbeta(a + d * x0, b + d * (n0 - x0))
  eb_ref <- function(x0, n0, X, N) optimize(lmarg, c(0, 1), maximum = TRUE, x0 = x0, n0 = n0, X = X, N = N, tol = 1e-10)$maximum
  eb_sp <- function(x0, n0, X, N) attr(binom.PP.EB(x = x0, n = n0, X = X, N = N, mix = TRUE), "powers")

  xh <- 20; nh <- 80; xc <- 13; nc <- 30; xt <- 18; nt <- 30
  d_sp <- eb_sp(xh, nh, xc, nc); d_ref <- eb_ref(xh, nh, xc, nc)
  sep <- binom.PP.EB.Sep(x = xh, n = nh, X = xc, N = nc, mix = TRUE)[[1]]
  d_sep <- (attr(sep, "pars")[1, 1] - 1) / xh
  a_post <- 1 + d_sp * xh + xc; b_post <- 1 + d_sp * (nh - xh) + nc - xc
  pr_sup <- integrate(function(p) dbeta(p, a_post, b_post) * pbeta(p, 1 + xt, 1 + nt - xt, lower.tail = FALSE), 0, 1)$value

  # 4. Gravestock & Held 2019 Table 1
  ms <- function(x, n, X, N) {
    comb <- attr(binom.PP.EB(x, n, X = X, N = N, mix = TRUE), "powers")
    sep <- get("ds", environment(binom.PP.EB.Sep(x, n, X = X, N = N, mix = FALSE)))[[1]]
    lp <- function(d) lbeta(1 + d * sum(x) + X, 1 + d * sum(n - x) + N - X) - lbeta(1 + d * sum(x), 1 + d * sum(n - x))
    pool <- optimize(lp, c(0, 1), maximum = TRUE, tol = 1e-10)$maximum
    lv <- function(d) lbeta(1 + sum(d * x) + X, 1 + sum(d * (n - x)) + N - X) - lbeta(1 + sum(d * x), 1 + sum(d * (n - x)))
    st <- as.matrix(expand.grid(rep(list(c(0.05, 0.5, 0.95)), length(x)))); best <- NULL
    for (i in seq_len(nrow(st))) {
      o <- optim(st[i, ], lv, method = "L-BFGS-B", lower = 0, upper = 1, control = list(fnscale = -1))
      if (is.null(best) || o$value > best$value) best <- o
    }
    list(comb = comb, comb_multistart = unname(best$par), sep = sep, pool = pool)
  }
  cure19 <- ms(c(50, 47, 70), c(88, 67, 111), 18, 34)
  mort19 <- ms(c(13, 15), c(88, 122), 7, 34)
  chk19 <- c(cure_sep = max(abs(cure19$sep - c(1, 0.12, 0.51))), cure_comb = max(abs(cure19$comb - c(1, 0, 0))),
             cure_pool = abs(cure19$pool - 0.25), cure_comb_vs_multistart = max(abs(cure19$comb - cure19$comb_multistart)),
             mort_sep_unlabelled = max(abs(sort(mort19$sep) - c(0.22, 1))), mort_comb_unlabelled = max(abs(sort(mort19$comb) - c(0, 1))),
             mort_pool = abs(mort19$pool - 0.21), mort_comb_vs_multistart = max(abs(mort19$comb - mort19$comb_multistart)))
  mort_rows_as_in_table <- isTRUE(mort19$sep[1] < mort19$sep[2])

  mort <- c(sp = eb_sp(49, 193, 61, 302), ref = eb_ref(49, 193, 61, 302), paper = 0.44)
  cure <- c(sp = eb_sp(62, 91, 111, 171), ref = eb_ref(62, 91, 111, 171), paper = 1)

  # tolerances (prespecified): StudyPrior vs optimize() within 1e-3 (spg default convergence is looser than optimize);
  # paper values reported to 2 decimals -> |diff| <= 0.005; Sep vs joint for H = 1 within 1e-3.
  chk <- c(tiny_sp_vs_ref = abs(d_sp - d_ref), sep_vs_joint = abs(d_sep - d_sp),
           mortality_sp_vs_paper = abs(mort[["sp"]] - 0.44), cure_sp_vs_paper = abs(cure[["sp"]] - 1),
           mortality_sp_vs_ref = abs(mort[["sp"]] - mort[["ref"]]))
  ok <- chk[["tiny_sp_vs_ref"]] < 1e-3 && chk[["sep_vs_joint"]] < 1e-3 && chk[["mortality_sp_vs_paper"]] <= 0.005 &&
    chk[["cure_sp_vs_paper"]] <= 0.005 && chk[["mortality_sp_vs_ref"]] < 1e-3 &&
    all(chk19[c("cure_sep", "cure_comb", "cure_pool", "mort_sep_unlabelled", "mort_comb_unlabelled", "mort_pool")] <= 0.005) &&
    all(chk19[c("cure_comb_vs_multistart", "mort_comb_vs_multistart")] < 1e-3)
  list(ok = ok, chk = chk, chk19 = chk19, cure19 = cure19, mort19 = mort19, mort_rows_as_in_table = mort_rows_as_in_table, d_sp = d_sp, d_ref = d_ref, d_sep = d_sep, a_post = a_post, b_post = b_post, pr_sup = pr_sup,
       mort = mort, cure = cure)
}, error = function(e) list(ok = NA, err = conditionMessage(e)))

if (is.na(res$ok)) {
  smoke_write(row_id, chosen, "StudyPrior", "failed", "smoke test errored", error = res$err)
} else {
  nums <- list(
    input = list(hist = "20/80", control = "13/30", treatment = "18/30", initial_prior = "Beta(1,1)"),
    delta_hat_studyprior = res$d_sp, delta_hat_optimize_reference = res$d_ref, delta_hat_binom_PP_EB_Sep = res$d_sep,
    control_posterior_given_delta_hat = c(a = res$a_post, b = res$b_post),
    p_control_mean = res$a_post / (res$a_post + res$b_post),
    prior_ess_delta_hat_n0 = res$d_sp * 80,
    prob_p_t_gt_p_c_exact = res$pr_sup,
    gravestock2017_mortality_49of193_to_61of302 = as.list(res$mort),
    gravestock2017_cure_62of91_to_111of171 = as.list(res$cure),
    gravestock_held2019_table1 = list(cure_18of34 = res$cure19, mortality_7of34 = res$mort19,
                                      mortality_study_order = "Kollef 13/88, Freire 15/122",
                                      mortality_rows_match_table_labels = res$mort_rows_as_in_table,
                                      paper = list(cure = list(sep = c(1, 0.12, 0.51), comb = c(1, 0, 0), pool = 0.25),
                                                   mortality = list(sep = c(Kollef = 0.22, Freire = 1), comb = c(Kollef = 0, Freire = 1), pool = 0.21))),
    abs_differences = as.list(res$chk), abs_differences_2019 = as.list(res$chk19),
    tolerances = list(sp_vs_optimize = 1e-3, vs_paper_2dp = 0.005, sep_vs_joint = 1e-3),
    versions = list(StudyPrior = as.character(packageVersion("StudyPrior")), BB = as.character(packageVersion("BB")),
                    VGAM = as.character(packageVersion("VGAM")), optimr = as.character(packageVersion("optimr"))))
  smoke_write(row_id, chosen, "StudyPrior", if (res$ok) "ok" else "failed",
              sprintf("delta_hat = %.4f (optimize reference %.4f); Gravestock & Held 2017 examples: %.3f (paper 0.44), %.3f (paper 1); 2019 Table 1 cure reproduced to %.3f, mortality values reproduced with study labels %s; P(p_t>p_c | delta_hat) = %.4f",
                      res$d_sp, res$d_ref, res$mort[["sp"]], res$cure[["sp"]],
                      max(res$chk19[c("cure_sep", "cure_comb", "cure_pool")]), if (res$mort_rows_as_in_table) "as printed" else "swapped", res$pr_sup),
              numbers = nums, error = if (res$ok) NULL else "a check exceeded its tolerance")
}
