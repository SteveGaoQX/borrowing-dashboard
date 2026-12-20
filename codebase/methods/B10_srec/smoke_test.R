source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B10 — srEC selective integration of external controls (Gao, Yang, Shan, Ye, Lipkovich, Faries 2025: Biometrika
# 112(2):asae069 for continuous outcomes; ICML 2025 / arXiv 2410.18409 for survival). Smoke test.
#
# Chosen code: SelectiveIntegrative 2.0 from github.com/Gaochenyin/SelectiveIntegrative (the repository the survival paper
# cites). It is already installed on this Mac (system library, installed 2025-07-21 with remotes from GitHub, RemoteSha
# c126485dda959982198b3deb93487e1a0a24350f); its source is snapshotted in codebase/packages/SelectiveIntegrative_Gaochenyin
# (see SOURCE.md there; the ./code copy from StatsBench was removed 2026-12-02, same R code). Exports srEC()
# (continuous) and srEC_Surv() (survival, RMST). Pure R, no compilation.
# Step 0 checks that the installed functions are the same code as the snapshot (deparsed bodies compared).
# Step 1: srEC() on a continuous example. Step 2: srEC_Surv() on a survival example.
# Needs SelectiveIntegrative 2.0, caret, glmnet, nleqslv and survival; where one is missing the result is not_run.
#
# Data: simulated here, three covariates X1 ~ N, X2 ~ Bernoulli, X3 ~ N. Trial n = 300 (2:1 randomisation, P(A=1) = 2/3);
# external controls n = 300 with shifted X1; 30% of the external controls carry an outcome bias that the covariates do
# not explain (continuous: +2 on Y; survival: hazard x2). Continuous truth: ATE = 1.
# Survival: exponential event times, log-hazard -2.5 + 0.3 X1 + 0.3 X2 - 0.2 X3 - 0.5 A, administrative censoring at
# uniform(4, 8); estimand RMST difference at tau = 4 (k_grid = 1:4, the package README's grid).
row_id <- "B10"; chosen <- "SelectiveIntegrative 2.0 (Gaochenyin/SelectiveIntegrative)"; pkg <- "SelectiveIntegrative"
need <- c("SelectiveIntegrative", "caret", "glmnet", "nleqslv", "survival")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (!length(miss) && !("data_rt" %in% names(formals(SelectiveIntegrative::srEC)))) miss <- "SelectiveIntegrative 2.0 (another version is installed)"
res <- if (length(miss)) list(status = "not_run", summary = "packages missing", numbers = list(),
                              error = paste("not installed here:", paste(miss, collapse = ", "))) else tryCatch({
  suppressPackageStartupMessages({ library(SelectiveIntegrative); library(survival); library(glmnet); library(caret) })
  root <- SMOKE_ROOT
  code_dir <- file.path(root, "codebase", "packages", "SelectiveIntegrative_Gaochenyin")

  ## ---- step 0: installed 2.0 == snapshot source? -------------------------------------------------
  src_env <- new.env()
  for (f in list.files(file.path(code_dir, "R"), full.names = TRUE)) sys.source(f, envir = src_env, keep.source = FALSE)
  ns <- asNamespace("SelectiveIntegrative")
  fns <- intersect(ls(src_env), ls(ns))
  same <- vapply(fns, function(f) identical(deparse(body(get(f, src_env))), deparse(body(get(f, ns)))) &&
                   identical(deparse(args(get(f, src_env))), deparse(args(get(f, ns)))), logical(1))
  pd <- packageDescription("SelectiveIntegrative")

  ## ---- data ----------------------------------------------------------------------------------------
  set.seed(20261019)
  n_rt <- 300L; n_ec <- 300L
  mkX <- function(n, mu1) cbind(X1 = rnorm(n, mu1), X2 = rbinom(n, 1, 0.5), X3 = rnorm(n))
  X_rt <- mkX(n_rt, 0); X_ec <- mkX(n_ec, 0.3)
  A_rt <- rbinom(n_rt, 1, 2 / 3)
  bad <- rbinom(n_ec, 1, 0.3)                                  # external controls with unexplained outcome bias
  mu <- function(X) 1 + X[, "X1"] + 0.5 * X[, "X2"] - 0.5 * X[, "X3"]
  Y_rt <- mu(X_rt) + 1.0 * A_rt + rnorm(n_rt)
  Y_ec <- mu(X_ec) + 2 * bad + rnorm(n_ec)

  ## ---- step 1: srEC (continuous), linear outcome model via caret 'glm' (README uses method = 'glm') ----
  t1 <- system.time(
    out <- srEC(data_rt = list(X = cbind(1, X_rt), A = A_rt, Y = Y_rt),
                data_ec = list(list(X = cbind(1, X_ec), A = 0, Y = Y_ec)), method = "glm"))[["elapsed"]]
  sel <- out$subset.idx
  est <- unlist(out$est); sdv <- unlist(out$sd)

  ## ---- step 2: srEC_Surv (survival; RMST difference) --------------------------------------------------
  hz <- function(X, A, extra) exp(-2.5 + 0.3 * X[, "X1"] + 0.3 * X[, "X2"] - 0.2 * X[, "X3"] - 0.5 * A + extra)
  te_rt <- rexp(n_rt, hz(X_rt, A_rt, 0)); te_ec <- rexp(n_ec, hz(X_ec, 0, log(2) * bad))
  fu_rt <- runif(n_rt, 4, 8); fu_ec <- runif(n_ec, 4, 8)
  data_rt <- data.frame(Y = pmin(te_rt, fu_rt), D = as.numeric(te_rt <= fu_rt), X_rt, A = A_rt)
  data_ec <- data.frame(Y = pmin(te_ec, fu_ec), D = as.numeric(te_ec <= fu_ec), X_ec)
  t2 <- system.time(
    outS <- srEC_Surv(data_rt = data_rt, data_ec = data_ec, k_grid = 1:4,
                      X.pred.R = c("X1", "X2", "X3"), X.pred.A = c("X1", "X2", "X3"),
                      X.pred.c = c("X1", "X2", "X3"), X.pred.f = c("A", "X1", "X2", "X3")))[["elapsed"]]
  rmst <- function(o) unname(o$est[nrow(o$est), "RMST"])
  ## RMST truth at tau = 4 under the trial covariate distribution, by Monte Carlo over trial-like covariates
  Xmc <- mkX(2e5, 0); h1 <- hz(Xmc, 1, 0); h0 <- hz(Xmc, 0, 0)
  rmst_true <- mean((1 - exp(-h1 * 4)) / h1) - mean((1 - exp(-h0 * 4)) / h0)
  selS <- outS$subset.idx

  stopifnot(all(same), length(fns) >= 2L, all(is.finite(est)), is.finite(rmst(outS$aipcw_lasso)))
  list(status = "ok",
       summary = sprintf("installed 2.0 == snapshot source (%d functions). srEC cont: AIPW %.3f (sd %.3f), final %.3f (sd %.3f), %d/%d ECs kept (%.0f%% of kept are biased; truth ATE 1). srEC_Surv RMST(4) diff: RCT-only %.3f, ACW all ECs %.3f, selective %.3f (%d ECs kept), truth %.3f; no SE returned",
                         length(fns), est[["AIPW"]], sdv[["AIPW"]], est[["ACW.final"]], sdv[["ACW.final"]],
                         length(sel), n_ec, 100 * mean(bad[sel]),
                         rmst(outS$aipcw.RCT), rmst(outS$aipcw), rmst(outS$aipcw_lasso), length(selS), rmst_true),
       numbers = list(
         source_check = list(functions_compared = fns, identical = as.list(same), RemoteUrl = "github.com/Gaochenyin/SelectiveIntegrative",
                             RemoteSha = pd$RemoteSha, Packaged = pd$Packaged, lib = dirname(find.package("SelectiveIntegrative"))),
         continuous = list(n_rt = n_rt, n_ec = n_ec, true_ate = 1, n_biased_ec = sum(bad), est = as.list(est), sd = as.list(sdv),
                           n_selected = length(sel), frac_biased_among_selected = mean(bad[sel]),
                           frac_biased_among_rejected = mean(bad[-sel]), runtime_s = t1),
         survival = list(k_grid = 1:4, tau = 4, events_rt = sum(data_rt$D), events_ec = sum(data_ec$D),
                         rmst_rct_only = rmst(outS$aipcw.RCT), rmst_acw_all = rmst(outS$aipcw), rmst_selective = rmst(outS$aipcw_lasso),
                         rmst_true_mc = rmst_true, n_selected = length(selS), frac_biased_among_selected = mean(bad[selS]),
                         se_returned = FALSE, runtime_s = t2)))
}, error = function(e) list(status = "failed", summary = "smoke test errored", numbers = list(), error = conditionMessage(e)))
smoke_write(row_id, chosen, pkg, res$status, res$summary, res$numbers, error = res$error)
