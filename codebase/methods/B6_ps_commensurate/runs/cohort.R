# B6 runs/1, 2 and 3: the shared cohort (trial 100 treated + 50 concurrent controls + 50 PS-matched external controls).
# Data: seed 20261019, the runs/2 generator (450 patients, outcomes drawn before matching). The 50 external controls
# were chosen once by psBayesborrow::psmatch(study ~ cov1 + cov2 + cov3, n.EC = 50, method.whomatch = "conc.treat",
# method.matching = "optimal") with MatchIt 4.5.5 and optmatch 0.10.8 (2026-11-23); their row numbers are in
# 1/matched_external_ids.json. The runs use those row numbers instead of re-matching, because psmatch's result depends
# on the MatchIt version: with MatchIt 4.8.1 / 4.8.2 (4.8.1 is the version in engines/renv.lock) the same call keeps only
# 32 of the same 50. b6_cohort(rematch = TRUE) re-runs psmatch with whatever MatchIt is installed.
b6_cohort <- function(ids_file, rematch = FALSE) {
  set.seed(20261019)
  gen <- function(n, study, treat, mu1, p2) data.frame(study = study, treat = treat, cov1 = rnorm(n, mu1), cov2 = rbinom(n, 1, p2), cov3 = rnorm(n))
  d <- rbind(gen(100, 1, 1, 0, 0.40), gen(50, 1, 0, 0, 0.40), gen(300, 0, 0, 0.4, 0.55))
  d$y <- rbinom(nrow(d), 1, plogis(-1 + 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + log(1.8) * d$treat))
  t_ev <- rexp(nrow(d), exp(-3 + 0.3 * d$cov1 + 0.3 * d$cov2 - 0.2 * d$cov3 + log(0.7) * d$treat))
  fu <- runif(nrow(d), 12, 36)
  d$time <- pmin(t_ev, fu); d$status <- as.integer(t_ev <= fu)
  d$yc <- 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + 0.4 * d$treat + rnorm(nrow(d))
  rownames(d) <- NULL
  ids <- if (rematch) {
    psBayesborrow::psmatch(study ~ cov1 + cov2 + cov3, data = d, n.EC = 50, method.whomatch = "conc.treat",
                           method.matching = "optimal", method.psorder = NULL)$subjid.EC
  } else jsonlite::fromJSON(ids_file)$row_numbers
  stopifnot(length(ids) == 50, all(d$study[ids] == 0))
  list(all = d, cohort = rbind(d[d$study == 1, ], d[ids, ]), ids = as.integer(ids))
}
b6_versions <- function() {
  v <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  list(R = R.version.string, psBayesborrow = v("psBayesborrow"), MatchIt = v("MatchIt"), optmatch = v("optmatch"), rstan = v("rstan"))
}
