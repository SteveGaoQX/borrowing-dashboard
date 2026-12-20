# B10 runs/5: repeated simulation of srEC (continuous, method = "glm") with known biased external controls.
#   Rscript selection_sim.R [reps = 500] [cores = 2]       writes selection_sim.csv
# Data as check_formulas.R (trial 300, 2:1; 300 ECs, X1 shifted by 0.3; ATE 1). Scenarios: no biased ECs; 30 % of the
# ECs with outcome bias +2; 30 % with +0.5. Per replicate: estimates and SEs of AIPW, ACW (full borrowing, srEC's r),
# ACW with the paper's r (Remark 1, check_formulas.R), the selective estimator (ACW.final), and how many biased and
# unbiased ECs were kept.
args <- as.integer(commandArgs(TRUE)); reps <- if (length(args) >= 1) args[1] else 500; cores <- if (length(args) >= 2) args[2] else 2
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(caret); library(parallel) })
here <- getwd(); source_lines <- readLines(file.path(here, "check_formulas.R"))
eval(parse(text = source_lines[grep("^ours <- function", source_lines):(grep("^rows <- list", source_lines) - 1)]))
scen <- data.frame(name = c("none", "bias2", "bias05"), share = c(0, 0.3, 0.3), size = c(0, 2, 0.5))
one <- function(k, r) {
  s <- scen[k, ]; seed <- 20261202 + 10000 * k + r; set.seed(seed)
  mkX <- function(n, mu1) cbind(X1 = rnorm(n, mu1), X2 = rbinom(n, 1, 0.5), X3 = rnorm(n))
  Xr <- mkX(300, 0); Xe <- mkX(300, 0.3); A <- rbinom(300, 1, 2 / 3); bad <- rbinom(300, 1, s$share)
  mu <- function(X) 1 + X[, "X1"] + 0.5 * X[, "X2"] - 0.5 * X[, "X3"]
  d <- list(Xr = Xr, Xe = Xe, A = A, Yr = mu(Xr) + A + rnorm(300), Ye = mu(Xe) + s$size * bad + rnorm(300))
  o <- ours(d)
  pk <- srEC(data_rt = list(X = cbind(1, Xr), A = A, Y = d$Yr), data_ec = list(list(X = cbind(1, Xe), A = 0, Y = d$Ye)),
             method = "glm")
  kept <- pk$subset.idx; fin <- if (is.null(pk$est$ACW.final)) pk$est$ACW.lasso else pk$est$ACW.final
  sdf <- if (is.null(pk$sd$ACW.final)) pk$sd$ACW.lasso else pk$sd$ACW.final
  data.frame(scenario = s$name, rep = r, seed = seed, n_bad = sum(bad), kept = length(kept), kept_bad = sum(bad[kept]),
             aipw = pk$est$AIPW, sd_aipw = pk$sd$AIPW, acw = unname(pk$est$ACW), sd_acw = unname(pk$sd$ACW),
             acw_paper_r = unname(o["acw_paper_r"]), final = c(fin), sd_final = c(sdf),
             r_code = unname(o["r_code"]), r_paper = unname(o["r_paper"]))
}
jobs <- expand.grid(r = seq_len(reps), k = seq_len(nrow(scen)))
res <- mclapply(seq_len(nrow(jobs)), function(j) tryCatch(one(jobs$k[j], jobs$r[j]), error = function(e) NULL),
                mc.cores = cores, mc.preschedule = TRUE)
out <- do.call(rbind, res); write.csv(out, "selection_sim.csv", row.names = FALSE)
cat("fits:", nrow(out), "of", nrow(jobs), "\n")
