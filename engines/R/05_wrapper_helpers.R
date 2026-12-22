# Helpers for engines that wrap a package's own model and fit it with CmdStan (psborrow2's commensurate prior is the
# first, 19_engine_commensurate.R). Each helper is small and independent, so another wrapper can use any of them:
#   route_engine()             the engine a method fitted to patient rows runs when none is named: the records engine
#                              with usable participant-level records, otherwise the calculation from the summaries
#   patient_frame()            one row per patient (outcome, treatment flag, external flag, covariates): the participant-
#                              level records (never rows rebuilt from summaries)
#   gcomp_draws()              per-draw control and treatment means averaged over the covariates of a population
#   cmdstan_setup()            psborrow2 / cmdstanr / CmdStan present, the persistent compile cache, the CmdStan version
#   cmdstan_cached()           evaluate a compile step with that cache and a lock shared by every R process
#   compile_lock_acquire() / compile_lock_release()   that lock: a directory holding its owner (host, pid, token)
#   cmdstan_check_chains()     stop if any chain did not finish (cmdstanr returns a fit with the finished chains only)
#   cmdstan_fit_diagnostics()  sampler diagnostics of a CmdStanMCMC fit; mcmc_warnings() turns them into result warnings
#   cmdstan_draws_by_chain()   draws of some variables in chain order (chain 1's iterations, then chain 2's, ...)
#   cmdstan_remove_files()     delete a fit's CSV and data files once its draws have been read
#   mcse_mean_chains()         Monte Carlo standard error of a posterior mean from chain-ordered draws

# ---- which calculation runs ---------------------------------------------------------------------------------------
# The methods fitted to patient rows (hdbayes: the power priors and their anchors; psborrow2: the commensurate prior) are
# fitted to participant-level records only; with summary data only, or records these engines cannot use, they are
# computed directly from the summaries. Rows are never rebuilt from summaries. Python decides this when a plan is drafted
# (src/dynborrow/data_route.py) and names the engine in the plan; route_engine() applies the same rule for a configuration
# that names none (tests/test_data_route.py checks that the two agree).
ROUTE_RECORDS_ENGINE <- c(NO_BORROW = "hdbayes", FULL_POOL = "hdbayes", PP_FIXED = "hdbayes", NPP = "hdbayes",
                          COMMENSURATE = "psborrow2", COMMENSURATE_SURV = "psborrow2")
route_direct_engine <- function(method_id, dataset) {
  ep <- endpoint_type(dataset)
  if (method_id %in% c("NO_BORROW", "FULL_POOL", "PP_FIXED")) return("analytic")
  if (identical(method_id, "NPP")) return("quadrature")
  if (identical(method_id, "COMMENSURATE")) return(if (identical(ep, "continuous")) "quadrature" else "rstan")
  if (identical(method_id, "COMMENSURATE_SURV")) return("rstan")
  NULL
}

# Why the records engine cannot fit this method on this dataset (NULL: it can). The dataset's own checks (records that
# disagree with the summaries are refused) are not repeated here. Mirrors data_route.records_reason.
route_records_reason <- function(method_id, dataset, params = list()) {
  pl <- dataset$participant_level
  hist <- dataset$historical %||% list()
  if (is.null(pl)) return("the dataset has summary data only")
  if (is_survival(dataset)) {
    if (identical(method_id, "NO_BORROW")) return(NULL)
    agg <- vapply(hist, function(h) !identical(h$format, "participant_level"), logical(1))
    if (any(agg)) {
      ids <- vapply(hist[agg], function(h) as.character(h$study_id), character(1))
      return(sprintf("external stud%s %s %s interval summaries only", if (length(ids) == 1) "y" else "ies",
                     paste(ids, collapse = ", "), if (length(ids) == 1) "has" else "have"))
    }
    return(NULL)
  }
  if (method_id %in% c("PP_FIXED", "NPP") && length(hist) > 1 && is.null(pl$columns$study)) {
    a0 <- unlist(params$a0)
    if (identical(method_id, "NPP") || length(unique(a0)) > 1)
      return(sprintf("the records have no study column, so their %d historical studies cannot each get their own discount", length(hist)))
  }
  NULL
}

route_engine <- function(method_id, dataset, params = list()) {
  if (is.null(route_records_reason(method_id, dataset, params))) ROUTE_RECORDS_ENGINE[[method_id]]
  else route_direct_engine(method_id, dataset) %||% ROUTE_RECORDS_ENGINE[[method_id]]
}

# The result's record of the calculation: "records" when the engine was fitted to the participant-level records,
# "summary" when it was computed from the summaries; `why` when records exist but could not be used.
route_calculation <- function(method_id, dataset, params, engine_name) {
  rec <- identical(engine_name, ROUTE_RECORDS_ENGINE[[method_id]])
  why <- if (!rec && !is.null(dataset$participant_level)) route_records_reason(method_id, dataset, params)
  # usable records, yet the calculation from the summaries ran: COMMENSURATE's tau_fixed / drop_external send the run
  # there, otherwise the configuration named that engine
  if (!rec && is.null(why) && !is.null(dataset$participant_level))
    why <- if (identical(method_id, "COMMENSURATE") && (!is.null(params$tau_fixed) || isTRUE(params$drop_external)))
      "the settings given (tau_fixed, drop_external) are read only by the calculation from the summaries"
    else sprintf("the configuration names engine %s", engine_name)
  c(list(route = if (rec) "records" else "summary", engine = engine_name, endpoint = dataset$endpoint$type),
    if (!is.null(why)) list(records_not_used = why))
}

# ---- patient rows -----------------------------------------------------------------------------------------------
# The patients a wrapped model is fitted to, as one data frame `data` with columns y, trt (1 = treatment arm), ext
# (1 = external control) and the covariates cov_1..cov_k (`labels` maps them to the dataset's column names): the
# participant-level records, which pl_issues() must accept (so they agree with the summary data and hold the external
# controls of every historical study). Covariates are fitted when `adjust` is TRUE and the records list some. Without
# usable records this stops: such data are computed from the summaries by another engine (route_engine()), never fitted
# to rows rebuilt from them. `who` names the method in that message.
# by_study = TRUE (models that give each historical study its own discount, e.g. the hdbayes power priors) adds a column
# study: 0 for the current trial, h for the h-th entry of dataset$historical; the records must then say which study each
# external control comes from (a study column, or a single historical study).
patient_frame <- function(dataset, adjust = TRUE, by_study = FALSE, who = "this engine") {
  if (!is.logical(adjust) || length(adjust) != 1 || is.na(adjust)) stop("adjust must be true or false", call. = FALSE)
  pl <- dataset$participant_level
  hist_ids <- vapply(dataset$historical %||% list(), function(h) as.character(h$study_id), character(1))
  refuse <- function(why) stop(sprintf("%s is fitted to participant-level records, and %s; on these data the method is computed directly from the summaries: draft the configuration again (it then names that calculation)",
                                       who, why), call. = FALSE)
  if (is.null(pl)) refuse("the dataset has summary data only")
  df <- tryCatch(read_participant_level(dataset), error = function(e) e)
  iss <- if (inherits(df, "error")) conditionMessage(df) else pl_issues(dataset, df)
  if (!length(iss) && by_study && length(hist_ids) > 1 && is.null(pl$columns$study))
    iss <- sprintf("the records have no study column, so their %d historical studies cannot each get their own discount", length(hist_ids))
  if (length(iss)) refuse(paste(iss, collapse = "; "))
  af <- pl_analysis_frame(dataset, df)
  fr <- af$frame
  data <- data.frame(y = fr$y, trt = as.integer(fr$arm == "treatment"), ext = as.integer(fr$grp == 0L))
  if (by_study) {
    st <- if (length(hist_ids) > 1) match(as.character(df[[pl$columns$study]]), hist_ids) else rep(1L, nrow(df))
    data$study <- ifelse(data$ext == 1L, st, 0L)
  }
  covs <- if (adjust) af$covariates else character()
  for (k in covs) data[[k]] <- fr[[k]]
  labels <- if (length(covs)) af$labels[covs] else setNames(character(), character())
  list(data = data, covariates = covs, labels = labels, source = "participant_level",
       n_current = sum(data$ext == 0L), n_external = sum(data$ext == 1L), warnings = character(),
       note = sprintf("participant-level records: %d current-trial patients and %d external controls; %s",
                      sum(data$ext == 0L), sum(data$ext == 1L),
                      if (length(covs)) paste("covariates", paste(labels, collapse = ", "))
                      else if (length(af$covariates)) "covariates not fitted (adjust = false)" else "no covariates in the records"))
}

# ---- g-computation over posterior draws ----------------------------------------------------------------------------
# Draw by draw, the control and treatment means of a population: control_s = mean_i g^-1(alpha_s + x_i' gamma_s),
# treatment_s = mean_i g^-1(alpha_s + beta_s + x_i' gamma_s), difference = treatment - control. alpha: the current-trial
# intercept, beta: the treatment coefficient (one value per draw); gamma: draws x covariates, columns in the order of X's
# columns; X: one row per member of the population averaged over (all current-trial participants), on the scale gamma
# applies to. Without covariates (X NULL or no columns) this is exactly g^-1(alpha) and g^-1(alpha + beta). With the
# identity link the difference is beta itself. Draws keep their order (pass them in chain order for an MCMC standard
# error). The logit case works through the draws in blocks of `block` so memory stays at N x block numbers.
gcomp_draws <- function(alpha, beta, gamma = NULL, X = NULL, link = c("logit", "identity"), block = 1000L) {
  link <- match.arg(link)
  S <- length(alpha)
  if (length(beta) != S) stop("gcomp_draws: alpha and beta need one value per draw", call. = FALSE)
  inv <- if (link == "logit") stats::plogis else identity
  K <- if (is.null(X)) 0L else ncol(X)
  if (K == 0L) {
    ctl <- inv(alpha); trt <- inv(alpha + beta)
  } else {
    X <- as.matrix(X); gamma <- as.matrix(gamma)
    if (nrow(X) == 0) stop("gcomp_draws: the population averaged over has no members", call. = FALSE)
    if (nrow(gamma) != S || ncol(gamma) != K) stop("gcomp_draws: gamma needs one row per draw and one column per covariate", call. = FALSE)
    if (link == "identity") {
      ctl <- alpha + drop(gamma %*% colMeans(X)); trt <- ctl + beta
    } else {
      ctl <- trt <- numeric(S)
      for (start in seq(1L, S, by = block)) {
        i <- start:min(S, start + block - 1L)
        eta <- sweep(X %*% t(gamma[i, , drop = FALSE]), 2, alpha[i], "+")      # N x draws
        ctl[i] <- colMeans(stats::plogis(eta))
        trt[i] <- colMeans(stats::plogis(sweep(eta, 2, beta[i], "+")))
      }
    }
  }
  data.frame(control = ctl, treatment = trt, difference = if (link == "identity") beta else trt - ctl)
}

# ---- CmdStan ---------------------------------------------------------------------------------------------------------
# The packages and the CmdStan installation a wrapped model needs (a clear error when one is missing), and the persistent
# compile cache: DYNBORROW_CMDSTAN_CACHE, or tools::R_user_dir("dynborrow", "cache"), with one sub-directory per CmdStan
# version (an executable built by another CmdStan version is never reused). cmdstanr names a program file after the hash
# of its code and recompiles only when the executable is missing or older than that file, so a new R process reuses an
# executable compiled earlier for the same code.
cmdstan_setup <- function(packages = c("psborrow2", "cmdstanr")) {
  for (p in unique(c(packages, "cmdstanr", "posterior"))) need_package(p)
  ver <- tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)
  if (is.null(ver) || !length(ver) || is.na(ver))
    stop("CmdStan was not found: install it (cmdstanr::install_cmdstan()) or point the CMDSTAN environment variable at an installation", call. = FALSE)
  ver <- as.character(ver)
  root <- Sys.getenv("DYNBORROW_CMDSTAN_CACHE", unset = "")
  if (!nzchar(root)) root <- tools::R_user_dir("dynborrow", "cache")
  dir <- file.path(root, paste0("cmdstan-", ver))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(dir) || file.access(dir, 2) != 0)
    stop(sprintf("the CmdStan compile cache %s is not writable; set DYNBORROW_CMDSTAN_CACHE to a writable directory", dir), call. = FALSE)
  list(version = ver, cache_dir = normalizePath(dir), cmdstan_path = cmdstanr::cmdstan_path())
}

# Evaluate `expr` (a step that writes and compiles a Stan program, e.g. psborrow2::create_analysis_obj) with cmdstanr
# writing program files into the cache of `cs` (from cmdstan_setup()), holding a lock shared by every R process that uses
# the cache, so two processes never build the same executable at the same time.
cmdstan_cached <- function(cs, expr, wait = 3600) {
  old <- options(cmdstanr_write_stan_file_dir = cs$cache_dir)
  on.exit(options(old), add = TRUE)
  lk <- compile_lock_acquire(file.path(cs$cache_dir, ".compile.lock"), wait = wait)
  on.exit(compile_lock_release(lk), add = TRUE)
  expr
}

# An interprocess lock: a directory (mkdir is atomic) with a file `owner` naming the holder's host, process id and a
# random token. A waiting process removes the lock only when its owner is gone: same host and that process no longer
# alive, or the lock older than `very_old` seconds (a holder on another host). A slow compile therefore keeps the lock
# however long it takes. Removing a stale lock is serialised by a second mkdir lock, `<lock>.reap`: only its holder
# checks staleness again and removes the lock, so two waiters can never both remove the same dead owner's lock (the
# second would delete the first one's new lock). If the owner file cannot be written, the directory is removed and
# the error raised, so no ownerless lock is left behind. Release removes the lock only if the owner file still
# carries our token, so we never delete a lock another process has taken since.
compile_lock_acquire <- function(lock, wait = 3600, very_old = 7200, poll = 0.25) {
  host <- Sys.info()[["nodename"]]; pid <- Sys.getpid()
  token <- paste(host, pid, format(Sys.time(), "%Y%m%d%H%M%OS6"), sample.int(.Machine$integer.max, 1), sep = "|")
  t0 <- Sys.time()
  repeat {
    if (dir.create(lock, showWarnings = FALSE)) {
      tryCatch(compile_lock_write_owner(lock, token), error = function(e) { unlink(lock, recursive = TRUE); stop(e) })
      return(list(lock = lock, token = token))
    }
    if (compile_lock_stale(lock, very_old) && compile_lock_reap(lock, very_old)) next
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > wait)
      stop(sprintf("waited %d s for the CmdStan compile lock %s, held by %s (remove it if that process is not compiling)%s",
                   as.integer(wait), lock, paste(compile_lock_owner(lock), collapse = " "),
                   if (dir.exists(paste0(lock, ".reap"))) sprintf("; %s.reap exists: if no process is reaping, remove it too", lock) else ""),
           call. = FALSE)
    Sys.sleep(poll)
  }
}

compile_lock_write_owner <- function(lock, token) writeLines(token, file.path(lock, "owner"))

# Remove `lock` if it is (still) stale, holding `<lock>.reap` while checking and removing. TRUE if this call removed it.
# Only the process that created `.reap` ever removes it (on exit), so no other process can delete a live `.reap` and two
# reapers can never run at once. Reaping takes milliseconds; a `.reap` left by a process killed in that moment is not
# cleared automatically: waiters then time out with an error that names it (compile_lock_acquire), to be removed by hand.
compile_lock_reap <- function(lock, very_old = 7200) {
  reap <- paste0(lock, ".reap")
  if (!dir.create(reap, showWarnings = FALSE)) return(FALSE)
  on.exit(unlink(reap, recursive = TRUE), add = TRUE)
  if (!compile_lock_stale(lock, very_old)) return(FALSE)
  unlink(lock, recursive = TRUE)
  TRUE
}

compile_lock_owner <- function(lock) {
  f <- file.path(lock, "owner")
  x <- tryCatch(if (file.exists(f)) readLines(f, n = 1, warn = FALSE) else character(), error = function(e) character())
  if (length(x)) x else NA_character_
}

compile_lock_stale <- function(lock, very_old = 7200) {
  age <- as.numeric(difftime(Sys.time(), file.mtime(lock), units = "secs"))
  if (!is.finite(age)) return(FALSE)                      # gone meanwhile: the next mkdir decides
  if (age > very_old) return(TRUE)
  own <- strsplit(compile_lock_owner(lock), "|", fixed = TRUE)[[1]]
  if (length(own) < 2 || is.na(own[1])) return(FALSE)     # owner not written yet (or unreadable): wait
  if (!identical(own[1], Sys.info()[["nodename"]])) return(FALSE)
  pid <- suppressWarnings(as.integer(own[2]))
  is.finite(pid) && !isTRUE(tools::pskill(pid, 0L))       # signal 0 tests whether the process exists
}

compile_lock_release <- function(lk) {
  if (identical(compile_lock_owner(lk$lock), lk$token)) unlink(lk$lock, recursive = TRUE)
  invisible(NULL)
}

# Sampler diagnostics of a CmdStanMCMC fit, under the names the rstan engines use: the largest Rhat and the smallest bulk
# ESS over `pars`, divergent transitions and iterations at the maximum tree depth (after warmup), the run's settings and
# the number of draws kept (draws_retained = chains x sampling iterations).
# cmdstanr returns a fit even when some chains failed, and reading its draws silently drops those chains; the draw
# counts and diagnostics would then describe fewer chains than were asked for. Every wrapper calls this after sampling.
cmdstan_check_chains <- function(fit, log = character(), label = "sampling") {
  rc <- tryCatch(as.integer(fit$return_codes()), error = function(e) NA_integer_)
  bad <- which(is.na(rc) | rc != 0L)
  if (!length(rc) || length(bad))
    stop(paste(c(sprintf("%s: %s of %d chains did not finish (CmdStan return codes %s); no result is reported from the remaining chains",
                         label, if (length(rc)) length(bad) else "all", length(rc), paste(rc, collapse = ", ")),
                 utils::tail(log[nzchar(log)], 5)), collapse = "\n"), call. = FALSE)
  invisible(TRUE)
}

cmdstan_fit_diagnostics <- function(fit, pars) {
  sm <- posterior::summarise_draws(fit$draws(pars, format = "draws_array"), "rhat", "ess_bulk")
  sd <- fit$sampler_diagnostics(format = "draws_array")
  md <- fit$metadata()
  extreme <- function(x, f) { x <- x[is.finite(x)]; if (length(x)) f(x) else NA_real_ }
  list(max_rhat = extreme(sm$rhat, max), min_ess_bulk = extreme(sm$ess_bulk, min),
       divergent_transitions = as.integer(sum(sd[, , "divergent__"])),
       max_treedepth_hits = as.integer(sum(sd[, , "treedepth__"] >= md$max_treedepth)),
       chains = as.integer(fit$num_chains()), iter = as.integer(md$iter_warmup + md$iter_sampling), warmup = as.integer(md$iter_warmup),
       draws_retained = as.integer(fit$num_chains() * md$iter_sampling),
       adapt_delta = md$adapt_delta, max_treedepth = as.integer(md$max_treedepth))
}

# A fit whose sampler clearly did not converge still returns its numbers (corner cases are warned, not refused), but the
# result's first warning says they are not reliable: max Rhat above 1.1, or divergent transitions in more than 1% of the
# retained draws. run_configuration() (90_run.R) puts warnings that start with "results not reliable" first.
UNRELIABLE_RHAT <- 1.1
UNRELIABLE_DIVERGENT_SHARE <- 0.01
unreliable_fit_warning <- function(diag) {
  rh <- diag$max_rhat %||% NA_real_; dv <- as.integer(diag$divergent_transitions %||% 0L); nd <- diag$draws_retained %||% NA_real_
  bad_rhat <- is.finite(rh) && rh > UNRELIABLE_RHAT
  bad_div <- is.finite(nd) && nd > 0 && dv > UNRELIABLE_DIVERGENT_SHARE * nd
  if (!bad_rhat && !bad_div) return(character())
  sprintf("results not reliable: the sampler did not converge (%s); do not use these numbers. Lengthen mcmc or check the data (for example arms with no events)",
          paste(c(if (bad_rhat) sprintf("max Rhat %.3f > %g", rh, UNRELIABLE_RHAT),
                  if (bad_div) sprintf("%d divergent transitions in %d draws, more than %d%%", dv, as.integer(nd), as.integer(100 * UNRELIABLE_DIVERGENT_SHARE))),
                collapse = "; "))
}

# The result warnings the rstan engines give for the same diagnostics; the not-reliable warning first when it applies.
mcmc_warnings <- function(diag) {
  w <- unreliable_fit_warning(diag)
  if (is.finite(diag$max_rhat %||% NA_real_) && diag$max_rhat > 1.05) w <- c(w, sprintf("max Rhat %.3f > 1.05", diag$max_rhat))
  if ((diag$divergent_transitions %||% 0L) > 0) w <- c(w, sprintf("%d divergent transitions", as.integer(diag$divergent_transitions)))
  if ((diag$max_treedepth_hits %||% 0L) > 0) w <- c(w, sprintf("%d iterations hit max treedepth", as.integer(diag$max_treedepth_hits)))
  w
}

# Draws of `pars` as a list of vectors in chain order, with the number of chains as attribute "chains" (the form
# decision_probs() takes for the MCMC standard error of a decision probability).
cmdstan_draws_by_chain <- function(fit, pars) {
  arr <- fit$draws(pars, format = "draws_array")
  structure(setNames(lapply(pars, function(p) as.vector(arr[, , p])), pars), chains = dim(arr)[2])
}

# cmdstanr leaves each fit's CSV files and data file in tempdir() until the R session ends; a simulation that fits
# thousands of datasets in one process would fill the disk. Call once every draw needed has been read.
cmdstan_remove_files <- function(fit) {
  files <- c(tryCatch(fit$output_files(), error = function(e) character()), tryCatch(fit$data_file(), error = function(e) character()))
  files <- files[!is.na(files) & nzchar(files)]
  if (length(files)) unlink(files)
  invisible(files)
}

# Monte Carlo standard error of the posterior mean of `x`, draws in chain order (`chains` chains of equal length):
# posterior::mcse_mean on the iterations x chains matrix, which accounts for the autocorrelation within chains. Without
# the chain structure (or posterior) it falls back to sd / sqrt(n), the independent-draw formula.
mcse_mean_chains <- function(x, chains = NULL) {
  n <- length(x)
  if (!is.null(chains) && chains >= 1 && n %% chains == 0 && n / chains >= 4 && requireNamespace("posterior", quietly = TRUE)) {
    v <- tryCatch(posterior::mcse_mean(matrix(x, ncol = chains)), error = function(e) NA_real_)
    if (is.finite(v)) return(v)
  }
  stats::sd(x) / sqrt(n)
}
