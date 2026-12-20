# Helpers for engines that wrap a package's own model and fit it with CmdStan (psborrow2's commensurate prior is the
# first, 19_engine_commensurate.R). Each helper is small and independent, so another wrapper can use any of them:
#   patient_frame()            one row per patient (outcome, treatment flag, external flag, covariates): the participant-
#                              level records when they can be used, otherwise rows rebuilt from the summary data
#   pseudo_patients()          n values whose mean and sd (n - 1 denominator) equal given values exactly
#   gcomp_draws()              per-draw control and treatment means averaged over the covariates of a population
#   cmdstan_setup()            psborrow2 / cmdstanr / CmdStan present, the persistent compile cache, the CmdStan version
#   cmdstan_cached()           evaluate a compile step with that cache and a lock shared by every R process
#   compile_lock_acquire() / compile_lock_release()   that lock: a directory holding its owner (host, pid, token)
#   cmdstan_check_chains()     stop if any chain did not finish (cmdstanr returns a fit with the finished chains only)
#   cmdstan_fit_diagnostics()  sampler diagnostics of a CmdStanMCMC fit; mcmc_warnings() turns them into result warnings
#   cmdstan_draws_by_chain()   draws of some variables in chain order (chain 1's iterations, then chain 2's, ...)
#   cmdstan_remove_files()     delete a fit's CSV and data files once its draws have been read
#   mcse_mean_chains()         Monte Carlo standard error of a posterior mean from chain-ordered draws

# ---- patient rows -----------------------------------------------------------------------------------------------
# n values with mean `mean` and sd `sd` exactly (sd with the n - 1 denominator, as the dataset's arm sd): evenly spaced
# normal quantiles, centred and rescaled. A normal likelihood with a common mean and sd for the group depends on the data
# only through n, the sum and the sum of squares, which these values reproduce, so for an outcome model without
# covariates they stand in for the group's patients exactly.
pseudo_patients <- function(n, mean, sd, label = "group") {
  n <- suppressWarnings(as.numeric(n)); mean <- suppressWarnings(as.numeric(mean)); sd <- suppressWarnings(as.numeric(sd))
  if (length(n) != 1 || !is.finite(n) || n < 2 || n != round(n))
    stop(sprintf("%s: rebuilding patients from a mean and an sd needs n >= 2 (n = %s)", label, format(n)), call. = FALSE)
  if (length(mean) != 1 || !is.finite(mean) || length(sd) != 1 || !is.finite(sd) || sd < 0)
    stop(sprintf("%s: needs a finite mean and an sd >= 0", label), call. = FALSE)
  z <- stats::qnorm(stats::ppoints(n))
  mean + sd * (z - mean(z)) / stats::sd(z)
}

# The patients a wrapped model is fitted to, as one data frame `data` with columns y, trt (1 = treatment arm), ext
# (1 = external control) and the covariates cov_1..cov_k (`labels` maps them to the dataset's column names).
# Participant-level records are used when the dataset has them, `adjust` is TRUE, they list at least one covariate and
# pl_issues() accepts them (so they agree with the summary data and hold the external controls of every historical
# study). Otherwise the rows are rebuilt from the summary data, without covariates: binary, one row per patient from the
# counts; continuous, pseudo_patients() per arm and per historical study. Historical studies become one external group
# (ext = 1). When records were there and covariates were wanted but cannot be used, `warnings` says why.
# by_study = TRUE (models that give each historical study its own discount, e.g. the hdbayes power priors) adds a column
# study: 0 for the current trial, h for the h-th entry of dataset$historical; binary summary rows are then built study by
# study, and records are used only if they say which study each external control comes from (a study column, or a single
# historical study). by_study = FALSE (the default, commensurate) returns exactly the frame it always did.
patient_frame <- function(dataset, adjust = TRUE, by_study = FALSE) {
  if (!is.logical(adjust) || length(adjust) != 1 || is.na(adjust)) stop("adjust must be true or false", call. = FALSE)
  pl <- dataset$participant_level
  covs <- unlist(pl$columns$covariates)
  hist_ids <- vapply(dataset$historical %||% list(), function(h) as.character(h$study_id), character(1))
  why <- NULL
  if (!is.null(pl) && adjust && length(covs)) {
    df <- tryCatch(read_participant_level(dataset), error = function(e) e)
    iss <- if (inherits(df, "error")) conditionMessage(df) else pl_issues(dataset, df)
    if (!length(iss) && by_study && length(hist_ids) > 1 && is.null(pl$columns$study))
      iss <- sprintf("the records have no study column, so their %d historical studies cannot each get their own discount", length(hist_ids))
    if (!length(iss)) {
      af <- pl_analysis_frame(dataset, df)
      fr <- af$frame
      data <- data.frame(y = fr$y, trt = as.integer(fr$arm == "treatment"), ext = as.integer(fr$grp == 0L))
      if (by_study) {
        st <- if (length(hist_ids) > 1) match(as.character(df[[pl$columns$study]]), hist_ids) else rep(1L, nrow(df))
        data$study <- ifelse(data$ext == 1L, st, 0L)
      }
      for (k in af$covariates) data[[k]] <- fr[[k]]
      return(list(data = data, covariates = af$covariates, labels = af$labels, source = "participant_level",
                  n_current = sum(data$ext == 0L), n_external = sum(data$ext == 1L), warnings = character(),
                  note = sprintf("participant-level records: %d current-trial patients and %d external controls; covariates %s",
                                 sum(data$ext == 0L), sum(data$ext == 1L), paste(af$labels, collapse = ", "))))
    }
    why <- paste(iss, collapse = "; ")
  }
  cur <- dataset$current; hist <- dataset$historical %||% list()
  if (is_continuous(dataset)) {
    groups <- c(list(list(arm = cur$control, trt = 0L, ext = 0L, study = 0L, label = "current control"),
                     list(arm = cur$treatment, trt = 1L, ext = 0L, study = 0L, label = "current treatment")),
                lapply(seq_along(hist), function(h) list(arm = hist[[h]], trt = 0L, ext = 1L, study = h,
                                                         label = sprintf("historical study %s", hist[[h]]$study_id))))
    data <- do.call(rbind, lapply(groups, function(g) {
      r <- data.frame(y = pseudo_patients(g$arm$n, g$arm$mean, g$arm$sd, g$label), trt = g$trt, ext = g$ext)
      if (by_study) r$study <- g$study
      r
    }))
    how <- "pseudo-patients with each arm's and each historical study's exact mean and sd"
  } else {
    rows <- function(n, x, trt, ext, label, study = NULL) {
      n <- as.numeric(n); x <- as.numeric(x)
      if (!is.finite(n) || !is.finite(x) || n < 0 || x < 0 || x > n || n != round(n) || x != round(x))
        stop(sprintf("%s: counts must be whole numbers with 0 <= x <= n", label), call. = FALSE)
      r <- data.frame(y = c(rep(1L, x), rep(0L, n - x)), trt = rep(trt, n), ext = rep(ext, n))
      if (!is.null(study)) r$study <- rep(as.integer(study), n)
      r
    }
    hc <- hist_counts(dataset)
    ext_rows <- if (by_study) do.call(rbind, c(list(rows(0, 0, 0L, 1L, "historical studies", 1L)),
                                               lapply(seq_len(hc$H), function(h) rows(hc$n[h], hc$x[h], 0L, 1L, sprintf("historical study %s", hc$id[h]), h))))
                else rows(sum(hc$n), sum(hc$x), 0L, 1L, "historical studies")
    data <- rbind(rows(cur$control$n, cur$control$x, 0L, 0L, "current control", if (by_study) 0L),
                  rows(cur$treatment$n, cur$treatment$x, 1L, 0L, "current treatment", if (by_study) 0L),
                  ext_rows)
    how <- "one row per patient from the counts"
  }
  warns <- if (is.null(why)) character() else
    sprintf("covariates not used: the participant-level records cannot be used (%s); fitted to the summary data without covariates", why)
  note <- sprintf("summary data (%s): %d current-trial patients and %d external controls, no covariates%s", how,
                  sum(data$ext == 0L), sum(data$ext == 1L),
                  if (!is.null(why)) " (the records could not be used)"
                  else if (!is.null(pl) && !adjust) " (adjust = false)"
                  else if (!is.null(pl)) " (the records list no covariates)" else "")
  list(data = data, covariates = character(), labels = setNames(character(), character()), source = "summary",
       n_current = sum(data$ext == 0L), n_external = sum(data$ext == 1L), warnings = warns, note = note)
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
          paste(c(if (bad_rhat) sprintf("max Rhat %.2f > %.1f", rh, UNRELIABLE_RHAT),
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
