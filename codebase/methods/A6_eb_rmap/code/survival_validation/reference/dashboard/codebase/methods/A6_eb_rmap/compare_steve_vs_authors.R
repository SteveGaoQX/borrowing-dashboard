# A6 EB-rMAP: Steve's WAIC_gated EB_rMAP() (code/steve_waic_gated/EB_rMAP_func.R) vs the authors' EBrmap::EB_rMAP()
# on the same inputs, binary and continuous. Writes compare_result.json next to this file.
#   Rscript codebase/methods/A6_eb_rmap/compare_steve_vs_authors.R
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
suppressPackageStartupMessages({ library(RBesT); library(dplyr); library(tibble); library(assertthat) })
here <- SMOKE_DIR
steve <- new.env(); sys.source(file.path(here, "code", "steve_waic_gated", "EB_rMAP_func.R"), envir = steve)
authors <- new.env(); sys.source(file.path(SMOKE_ROOT, "codebase", "packages", "EBrmap", "R", "EB_rMAP.R"), envir = authors)
as_em <- function(m, em) structure(m, class = c(em, "EM", class(m)))   # the authors' function expects an EM-fit object (class[3])

## binary: informative = Beta(21, 61) (20/80 historical), vague Beta(1, 1), current n = 30, ppp_cut 0.75 (WOW binary runs)
mb <- mixbeta(c(1, 21, 61)); vb <- mixbeta(c(1, 1, 1))
s_b <- steve$EB_rMAP(mb, vb, ppp_cut = 0.75, n = 30)
a_b <- authors$EB_rMAP(as_em(mb, "EMbmm"), vb, ppp_cut = 0.75, n = 30)
bin_max_diff <- max(abs(s_b$wdt$w_eb - a_b$wdt$w_eb))

## continuous: WOW setting, data sigma = 3, vague N(0, 10^2) (SE_0 = 10), historical mean 0.5 with n_h = 100, current n = 50, ppp_cut 0.80
sigma <- 3
mn <- mixnorm(c(1, 0.5, sigma / sqrt(100)), sigma = sigma); vn <- mixnorm(c(1, 0, 10), sigma = sigma)
s_n <- steve$EB_rMAP(mn, vn, ppp_cut = 0.80, n = 50, y_range = c(-1.5, 2.5), nbreak = 41)
a_n <- authors$EB_rMAP(as_em(mn, "EMnmm"), vn, ppp_cut = 0.80, n = 50, y_range = c(-1.5, 2.5), nbreak = 41)
cont <- tibble(y = round(s_n$wdt$y, 3), w_steve = s_n$wdt$w_eb, w_authors = a_n$wdt$w_eb)
## same continuous inputs but the authors' convention (vague SD = data sigma): both versions must agree
vn_unit <- mixnorm(c(1, 0, sigma), sigma = sigma)
s_u <- steve$EB_rMAP(mn, vn_unit, ppp_cut = 0.80, n = 50, y_range = c(-1.5, 2.5), nbreak = 41)
a_u <- authors$EB_rMAP(as_em(mn, "EMnmm"), vn_unit, ppp_cut = 0.80, n = 50, y_range = c(-1.5, 2.5), nbreak = 41)
unit_max_diff <- max(abs(s_u$wdt$w_eb - a_u$wdt$w_eb))

print(as.data.frame(cont[seq(1, nrow(cont), by = 4), ]), row.names = FALSE)
cat(sprintf("binary: max |w_steve - w_authors| over y = 0..30: %.3g\n", bin_max_diff))
cat(sprintf("continuous, vague SD 10, sigma 3: max |w diff| %.3g; mean w steve %.3f vs authors %.3f; y values where they differ: %d of %d\n",
            max(abs(cont$w_steve - cont$w_authors)), mean(cont$w_steve), mean(cont$w_authors), sum(cont$w_steve != cont$w_authors), nrow(cont)))
cat(sprintf("continuous, vague SD = sigma (authors' convention): max |w diff| %.3g\n", unit_max_diff))
jsonlite::write_json(list(date = format(Sys.time(), "%Y-%m-%d %H:%M %Z"), binary_max_abs_diff = bin_max_diff,
                          continuous_sd10_max_abs_diff = max(abs(cont$w_steve - cont$w_authors)),
                          continuous_sd10_mean_w_steve = mean(cont$w_steve), continuous_sd10_mean_w_authors = mean(cont$w_authors),
                          continuous_sd10_table = cont, continuous_unit_max_abs_diff = unit_max_diff,
                          rbest = as.character(packageVersion("RBesT"))),
                     file.path(here, "compare_result.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
