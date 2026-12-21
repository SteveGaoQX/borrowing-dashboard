# PS-SAM (SAMprior PS_prior -> SAM_weight -> SAM_prior -> RBesT::postmix): the binary smoke-test checks of
# codebase/methods/B4_ps_sam/smoke_result.json as engine tests, the PS prior against an independent glm / trimming / Kish
# recomputation, the SAM weight against the closed-form likelihood-ratio test, continuous results against the official
# package calls and against RWD_lang's own PS_SAM block (fixture), degenerate weights (0 = NO_BORROW with the plan's vague
# prior, 1 = the PS-weighted prior alone), the weight under conflict, diagnostics and input rejection. PS_SAM 1.2: binary
# informative prior = the paper's initial Beta(1, 1) + PS_prior.beta's Beta; continuous vague component = SAMprior's
# unit-information default; delta required on both endpoints.
skip_if_not_installed("SAMprior")
skip_if_not_installed("MatchIt")

examples_dir <- normalizePath(file.path(root, "..", "examples", "datasets"))
fixtures_dir <- normalizePath(file.path(testthat::test_path(), "fixtures"))

load_ds <- function(name, dir = examples_dir) {
  p <- file.path(dir, paste0(name, ".json"))
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
ps_sam_env <- function(params = list(), estimand = example_estimand(), rules = list(), seed = 7, n_draws = 20000)
  list(config = list(config_id = "ps_sam", method_id = "PS_SAM", role = "primary", label = "PS-SAM", params = params),
       estimand = estimand, execution = example_execution(seed = seed, n_draws = n_draws), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.2")
anchor_env <- function(method_id, estimand) {
  e <- ps_sam_env(estimand = estimand); e$config$method_id <- method_id; e$config$config_id <- tolower(method_id)
  e$config$params <- closed_form_anchor(method_id); e
}
normal_estimand <- function(mean = 0, sd = 1000)
  list(quantities = list("mean_control", "mean_treatment", "mean_difference"),
       treatment_prior = list(dist = "normal", mean = mean, sd = sd), control_vague_prior = list(dist = "normal", mean = mean, sd = sd))
beta_matrix <- function(cpm) rbind(vapply(cpm, `[[`, 0, "weight"), vapply(cpm, `[[`, 0, "a"), vapply(cpm, `[[`, 0, "b"))
normal_matrix <- function(cpm) rbind(vapply(cpm, `[[`, 0, "weight"), vapply(cpm, `[[`, 0, "mean"), vapply(cpm, `[[`, 0, "sd"))
mc_tol <- function(p, n) 4 * sqrt(max(p * (1 - p), 1e-4) / n)

# Independent recomputation of SAMprior's PS_prior (Weighting) from the control rows: base-R glm on a covariate matrix
# (no MatchIt, no formula text), trimming, odds weights e / (1 - e), Kish n* = (sum w)^2 / sum w^2, rescaled weights.
recompute_ps_prior <- function(ds, trim = c(0.1, 0.9)) {
  df <- read_participant_level(ds); cols <- ds$participant_level$columns
  ctl <- df[df[[cols$arm]] == "control", ]
  G <- as.integer(ctl[[cols$source]] == "current"); y <- ctl[[cols$outcome]]
  X <- as.matrix(ctl[unlist(cols$covariates)])
  e <- unname(stats::glm(G ~ X, family = stats::binomial())$fitted.values)
  keep <- G == 0 & e >= trim[1] & e <= trim[2]
  w <- e[keep] / (1 - e[keep]); nstar <- sum(w)^2 / sum(w^2); wc <- w / sum(w) * nstar; yk <- y[keep]
  m <- sum(wc * yk) / sum(wc); v <- sum(wc * (yk - m)^2) / (nstar - 1)
  list(n_external = sum(G == 0), n_retained = sum(keep), nstar = nstar, beta = c(sum(wc * yk), nstar - sum(wc * yk)),
       normal = c(m, sqrt(v / nstar)), sigma = sqrt(v), yc = y[G == 1], ctl = ctl, G = G, e = e, keep = keep, w = w)
}

# a modified copy of a participant-level dataset (records and the matching aggregate view) in a temp dir
modified_dataset <- function(ds, edit_records = identity, edit_dataset = function(d, df) d) {
  df <- edit_records(read_participant_level(ds))
  dir <- tempfile("pssam"); dir.create(dir)
  utils::write.csv(df, file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"
  ds <- edit_dataset(ds, df); attr(ds, "base_dir") <- dir; ds
}

test_that("the binary smoke test (smoke_result.json) plus the initial Beta(1, 1) comes out of the engine", {
  # smoke_result.json documents SAMprior's own calls (no initial Beta); PS_SAM 1.2 adds the paper's Beta(1, 1) to that
  # prior, so the weight and the posterior are the closed-form LRT and conjugate update of Beta(51.166, 69.941)
  ds <- load_ds("synthetic_pscl_imbalanced_v1")
  r <- run_configuration(ps_sam_env(list(delta = 0.2, trim = list(0.1, 0.9)), seed = 20261019), ds)
  expect_equal(r$status, "ok")
  inf <- r$borrowing$control_prior_mixture[[1]]
  expect_equal(inf$component, "ps_informative_1")
  expect_equal(c(inf$a, inf$b), c(51.16585057, 69.94072405), tolerance = 1e-8)   # 1 + PS_prior.beta's Beta(50.166, 68.941)
  dg <- r$borrowing$ps_diagnostics
  expect_equal(dg$weighting$kish_ess, 119.10657461, tolerance = 1e-8)
  expect_equal(c(dg$trimming$n_external, dg$trimming$n_retained), c(300, 160))
  expect_equal(r$borrowing$weight$value, 0.96698053, tolerance = 1e-8)   # 0.96517289 without the initial Beta
  expect_equal(r$borrowing$weight$definition, "sam_data_dependent_weight")
  expect_equal(r$estimates$p_control$mean, 0.42770924, tolerance = 1e-8)   # 0.42686612 without
  expect_equal(r$estimates$p_control$sd, 0.03803699, tolerance = 1e-6)
  expect_false(any(grepl("differs from the engine's", r$warnings)))
})

test_that("the PS prior equals an independent glm / trimming / Kish recomputation (binary and continuous, two trims)", {
  cases <- list(list("synthetic_pscl_balanced_v1", 0.15), list("synthetic_pscl_imbalanced_v1", 0.15), list("synthetic_pscl_poor_overlap_v1", 0.15),
                list("synthetic_pscl_continuous_imbalanced_v1", 1.5))
  for (cs in cases) for (tr in list(c(0.1, 0.9), c(0.01, 0.99))) {
    ds <- load_ds(cs[[1]]); cont <- is_continuous(ds); ref <- recompute_ps_prior(ds, tr)
    est <- if (cont) normal_estimand(0, 100 * ds$current$control$sd) else example_estimand()
    r <- run_configuration(ps_sam_env(list(delta = cs[[2]], trim = as.list(tr)), est), ds)
    info <- paste(cs[[1]], paste(tr, collapse = "-"))
    expect_equal(r$status, "ok", info = info)
    inf <- r$borrowing$control_prior_mixture[[1]]
    if (cont) expect_equal(c(inf$mean, inf$sd), ref$normal, tolerance = 1e-10, info = info) else expect_equal(c(inf$a, inf$b), ref$beta + 1, tolerance = 1e-10, info = info)
    dg <- r$borrowing$ps_diagnostics
    expect_equal(dg$weighting$kish_ess, ref$nstar, tolerance = 1e-10, info = info)
    expect_equal(r$borrowing$conflict_diagnostics$kish_ess, ref$nstar, tolerance = 1e-10, info = info)
    expect_equal(c(dg$trimming$n_external, dg$trimming$n_retained, dg$trimming$n_trimmed), c(ref$n_external, ref$n_retained, ref$n_external - ref$n_retained), info = info)
    if (cont) expect_equal(dg$informative_prior$sigma, ref$sigma, tolerance = 1e-10, info = info)
    expect_false(any(grepl("differs from the engine's", r$warnings)), info = info)
    # SAMprior's documented generic PS_prior (which picks .beta / .norm from the outcome values) gives the same prior
    # (binary: before the engine's initial Beta(1, 1))
    dat <- data.frame(G = ref$G, A = 0L, Y = ref$ctl[[ds$participant_level$columns$outcome]], ref$ctl[unlist(ds$participant_level$columns$covariates)])
    pkg <- suppressMessages(SAMprior::PS_prior(formula = paste("G ~", paste(unlist(ds$participant_level$columns$covariates), collapse = " + ")),
                                               data = dat, outcome = "Y", study = "G", treat = "A", ps.method = "Weighting", trim = tr))
    expect_equal(unname(pkg[2:3, 1]), if (cont) ref$normal else ref$beta, tolerance = 1e-10, info = info)
  }
})

test_that("binary SAM weight equals the closed-form LRT and SAM_weight; prior equals SAM_prior; posterior equals postmix", {
  ds <- load_ds("synthetic_pscl_imbalanced_v1")
  ref <- recompute_ps_prior(ds)
  yc <- ref$yc; n <- length(yc); x <- sum(yc); ab <- ref$beta + 1; th <- ab[1] / sum(ab)
  if_prior <- RBesT::mixbeta(c(1, ab[1], ab[2]))   # the paper's Beta(1 + sum w*y, 1 + n* - sum w*y)
  for (delta in c(0.05, 0.1, 0.2)) {
    r <- run_configuration(ps_sam_env(list(delta = delta)), ds)
    R <- max(dbinom(x, n, min(th + delta, 0.99)), dbinom(x, n, max(th - delta, 0.01))) / dbinom(x, n, th)
    expect_equal(r$borrowing$weight$value, 1 / (1 + R), tolerance = 1e-12)
    expect_equal(r$borrowing$conflict_diagnostics$likelihood_ratio_R, R, tolerance = 1e-12)
    expect_equal(r$borrowing$conflict_diagnostics$theta_h, th, tolerance = 1e-12)
    w_pkg <- unname(suppressMessages(SAMprior::SAM_weight(if.prior = if_prior, delta = delta, data = yc)))
    expect_equal(r$borrowing$weight$value, w_pkg, tolerance = 1e-12)
    prior_pkg <- suppressMessages(SAMprior::SAM_prior(if.prior = if_prior, nf.prior = RBesT::mixbeta(c(1, 1, 1)), weight = w_pkg))
    expect_equal(beta_matrix(r$borrowing$control_prior_mixture), unname(prior_pkg[1:3, ]), tolerance = 1e-10)
    post <- RBesT::postmix(prior_pkg, r = x, n = n)
    expect_equal(r$estimates$p_control$mean, unname(summary(post)["mean"]), tolerance = 1e-10)
    expect_equal(r$estimates$p_control$sd, unname(summary(post)["sd"]), tolerance = 1e-10)
    expect_equal(r$borrowing$conflict_diagnostics$posterior_informative_weight, unname(post[1, 1]), tolerance = 1e-10)
  }
  # an explicit vague component replaces the plan's control_vague_prior
  r2 <- run_configuration(ps_sam_env(list(delta = 0.1, nf_prior = list(dist = "beta", a = 0.5, b = 0.5))), ds)
  expect_equal(beta_matrix(r2$borrowing$control_prior_mixture)[2:3, 2], c(0.5, 0.5))
  expect_equal(r2$borrowing$conflict_diagnostics$nf_prior_source, "params nf_prior")
})

test_that("prior odds: odds 1 is the default LRT weight, other odds give SAMprior's PPR weight 1 / (1 + R / odds)", {
  ds <- load_ds("synthetic_pscl_imbalanced_v1")
  ref <- recompute_ps_prior(ds); ab <- ref$beta + 1; if_prior <- RBesT::mixbeta(c(1, ab[1], ab[2])); th <- ab[1] / sum(ab)
  run <- function(p) run_configuration(ps_sam_env(p), ds)
  base <- run(list(delta = 0.1)); one <- run(list(delta = 0.1, prior_odds = 1)); q <- run(list(delta = 0.1, prior_odds = 0.25))
  expect_identical(one$borrowing$weight$value, base$borrowing$weight$value)
  expect_identical(one$estimates, base$estimates)
  expect_equal(one$borrowing$conflict_diagnostics$method, "LRT")
  R <- base$borrowing$conflict_diagnostics$likelihood_ratio_R
  w_pkg <- unname(suppressMessages(SAMprior::SAM_weight(if.prior = if_prior, theta.h = th, method.w = "PPR", prior.odds = 0.25, delta = 0.1, data = ref$yc)))
  expect_equal(q$borrowing$weight$value, w_pkg, tolerance = 1e-12)
  expect_equal(q$borrowing$weight$value, 1 / (1 + R / 0.25), tolerance = 1e-12)
  expect_lt(q$borrowing$weight$value, base$borrowing$weight$value)
  expect_equal(q$borrowing$conflict_diagnostics[c("method", "prior_odds")], list(method = "PPR", prior_odds = 0.25))
  expect_match(q$borrowing$weight$note, "R / 0.25", fixed = TRUE)
  expect_match(q$engine$function_name %||% paste(unlist(q$engine), collapse = " "), "PPR weight on the log scale", fixed = TRUE)
  prior_pkg <- suppressMessages(SAMprior::SAM_prior(if.prior = if_prior, nf.prior = RBesT::mixbeta(c(1, 1, 1)), weight = w_pkg))
  expect_equal(beta_matrix(q$borrowing$control_prior_mixture), unname(prior_pkg[1:3, ]), tolerance = 1e-10)
  # as delta -> 0, R -> 1 whatever the data: the weight tends to odds / (1 + odds) (1/2 under LRT)
  expect_equal(run(list(delta = 1e-6, prior_odds = 0.1))$borrowing$weight$value, 0.1 / 1.1, tolerance = 1e-5)
  expect_equal(run(list(delta = 1e-6))$borrowing$weight$value, 0.5, tolerance = 1e-5)
  for (bad in list(0, -1, "a", c(0.1, 0.2), NA_real_, NaN, Inf, TRUE)) expect_equal(run(list(delta = 0.1, prior_odds = bad))$status, "failed")
  expect_gt(run(list(delta = 0.1, prior_odds = 2))$borrowing$weight$value, base$borrowing$weight$value)   # odds above 1 borrow more
  # continuous: the same rule on the normal path (R recorded by the engine; LRT R itself is checked in the tests above)
  dc <- load_ds("synthetic_pscl_continuous_imbalanced_v1"); est <- normal_estimand()
  rules <- list(list(name = "rule", quantity = "mean_difference", direction = "greater", threshold = 0, probability = 0.975))
  rc <- function(p) run_configuration(ps_sam_env(p, estimand = est, rules = rules), dc)
  cb <- rc(list(delta = 1.5)); c1 <- rc(list(delta = 1.5, prior_odds = 1)); cq <- rc(list(delta = 1.5, prior_odds = 0.1))
  expect_identical(c1$estimates, cb$estimates)
  expect_identical(c1$decision_probabilities, cb$decision_probabilities)
  expect_identical(c1$borrowing$weight$value, cb$borrowing$weight$value)
  Rc <- cb$borrowing$conflict_diagnostics$likelihood_ratio_R
  expect_equal(cq$borrowing$weight$value, 1 / (1 + Rc / 0.1), tolerance = 1e-10)
  expect_equal(cq$borrowing$conflict_diagnostics$method, "PPR")
})

test_that("continuous PS-SAM equals the official package calls with SAMprior's default unit-information vague component", {
  ds <- load_ds("synthetic_pscl_continuous_imbalanced_v1")
  ref <- recompute_ps_prior(ds)
  dat <- data.frame(G = ref$G, A = 0, Y = ref$ctl$outcome, ref$ctl[c("x1", "x2", "x3", "x4")])
  hp <- suppressMessages(SAMprior::PS_prior.norm(formula = "G ~ x1 + x2 + x3 + x4", data = dat, distance = "glm", ps.method = "Weighting",
                                                 outcome = "Y", study = "G", treat = "A", trim = c(0.1, 0.9)))
  expect_equal(unname(hp[2:3, 1]), ref$normal, tolerance = 1e-10)
  expect_equal(RBesT::sigma(hp), ref$sigma, tolerance = 1e-10)
  yc <- ref$yc; s0 <- 100 * ds$current$control$sd
  delta <- 0.2 * sd(yc)
  r <- run_configuration(ps_sam_env(list(delta = delta), normal_estimand(0, s0)), ds)
  expect_equal(r$status, "ok")
  cd <- r$borrowing$conflict_diagnostics
  expect_equal(cd$delta, delta, tolerance = 1e-12)
  expect_equal(cd$delta_source, "plan")
  expect_match(cd$nf_prior_source, "SAMprior's default unit-information")
  w <- unname(suppressMessages(SAMprior::SAM_weight(if.prior = hp, delta = delta, data = yc)))
  expect_equal(r$borrowing$weight$value, w, tolerance = 1e-10)
  m <- mean(yc); n <- length(yc); s <- sd(yc); th <- ref$normal[1]
  R <- exp(max(-n * delta * (delta - 2 * m + 2 * th) / (2 * s^2), -n * delta * (delta + 2 * m - 2 * th) / (2 * s^2)))
  expect_equal(w, 1 / (1 + R), tolerance = 1e-10)
  expect_equal(cd$likelihood_ratio_R, R, tolerance = 1e-10)
  sp <- suppressMessages(SAMprior::SAM_prior(if.prior = hp, weight = w))   # SAMprior's default nf.prior
  expect_equal(normal_matrix(r$borrowing$control_prior_mixture), unname(sp[1:3, ]), tolerance = 1e-10)
  expect_equal(normal_matrix(r$borrowing$control_prior_mixture)[2:3, 2], c(ref$normal[1], ref$sigma), tolerance = 1e-10)   # N(theta_h, s*^2)
  post <- RBesT::postmix(sp, data = yc)
  expect_equal(r$estimates$mean_control$mean, unname(summary(post)["mean"]), tolerance = 1e-10)
  expect_equal(r$estimates$mean_control$sd, unname(summary(post)["sd"]), tolerance = 1e-10)
  # prior ESS in patients with the PS-weighted external SD, as RBesT::ess(sigma = ) computes it
  ess <- setNames(vapply(r$borrowing$prior_ess, `[[`, 0, "value"), vapply(r$borrowing$prior_ess, `[[`, "", "definition"))
  expect_equal(unname(ess["elir"]), unname(suppressMessages(RBesT::ess(sp, "elir", sigma = RBesT::sigma(hp)))), tolerance = 1e-8)
  # an explicit delta and vague component
  r2 <- run_configuration(ps_sam_env(list(delta = 3, nf_prior = list(mean = 20, sd = 50)), normal_estimand(0, s0)), ds)
  expect_equal(r2$borrowing$conflict_diagnostics$delta, 3)
  expect_equal(normal_matrix(r2$borrowing$control_prior_mixture)[2:3, 2], c(20, 50))
})

test_that("RWD_lang's PS_SAM block (exp 26, seed 1; SAMprior 2.0.0) is reproduced with RWD_lang's settings", {
  ds <- load_ds("rwd_lang_exp26_seed1", fixtures_dir)
  ex <- read_json_file(file.path(fixtures_dir, "rwd_lang_exp26_seed1.expected.json"))
  est <- normal_estimand(0, 5)   # RWD_lang: N(0, 5^2) for the treatment arm and for the vague component
  rules <- list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0))
  nd <- 400000
  r <- run_configuration(ps_sam_env(list(delta = ex$settings$delta, nf_prior = list(mean = 0, sd = 5)), est, rules, n_draws = nd), ds)
  expect_equal(r$status, "ok")
  inf <- r$borrowing$control_prior_mixture[[1]]
  expect_equal(c(inf$mean, inf$sd), c(ex$hist_prior$mean, ex$hist_prior$sd), tolerance = 1e-10)
  expect_equal(r$borrowing$ps_diagnostics$informative_prior$sigma, ex$hist_prior$sigma, tolerance = 1e-10)
  expect_equal(r$borrowing$ps_diagnostics$trimming$n_retained, ex$n_retained)
  expect_equal(r$borrowing$weight$value, ex$sam_weight, tolerance = 1e-10)
  pm <- function(l) rbind(vapply(l, `[[`, 0, "weight"), vapply(l, `[[`, 0, "mean"), vapply(l, `[[`, 0, "sd"))
  expect_equal(normal_matrix(r$borrowing$control_prior_mixture), pm(ex$sam_prior), tolerance = 1e-10)
  pc <- pm(ex$post_control)
  mu <- sum(pc[1, ] * pc[2, ])
  expect_equal(r$estimates$mean_control$mean, mu, tolerance = 1e-10)
  expect_equal(r$estimates$mean_control$sd, sqrt(sum(pc[1, ] * (pc[3, ]^2 + pc[2, ]^2)) - mu^2), tolerance = 1e-10)
  expect_equal(c(r$estimates$mean_treatment$mean, r$estimates$mean_treatment$sd), c(ex$post_treatment$mean, ex$post_treatment$sd), tolerance = 1e-10)
  p <- r$decision_probabilities[[1]]$posterior_probability   # exact normal mixture here, RBesT::pmixdiff (also exact for normal mixtures) in RWD_lang
  expect_equal(p, ex$p_mean_difference_gt_0, tolerance = 1e-8)
  expect_equal(as.numeric(p > 0.95), ex$decision)
  # without nf_prior the vague component is SAMprior's unit-information N(theta_h, s*^2) (PS_SAM 1.2) instead of RWD_lang's
  # N(0, 5^2); the PS prior is the same
  d <- run_configuration(ps_sam_env(list(delta = ex$settings$delta), est), ds)
  expect_equal(normal_matrix(d$borrowing$control_prior_mixture)[2:3, 1], normal_matrix(r$borrowing$control_prior_mixture)[2:3, 1], tolerance = 1e-12)
  expect_equal(normal_matrix(d$borrowing$control_prior_mixture)[2:3, 2], c(ex$hist_prior$mean, ex$hist_prior$sigma), tolerance = 1e-10)
})

test_that("degenerate weights: w = 0 is NO_BORROW with the plan's vague prior, w = 1 is the PS-weighted prior alone", {
  rules <- list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0))
  ds <- load_ds("synthetic_pscl_imbalanced_v1")
  ref <- recompute_ps_prior(ds); x <- sum(ref$yc); n <- length(ref$yc)
  # delta = 1 puts theta_h +- delta at SAMprior's clipping bounds 0.01 / 0.99, so R vanishes and w = 1
  r1 <- run_configuration(ps_sam_env(list(delta = 1), rules = rules), ds)
  expect_gt(r1$borrowing$weight$value, 1 - 1e-12)
  a <- ref$beta[1] + 1 + x; b <- ref$beta[2] + 1 + n - x
  expect_equal(r1$estimates$p_control$mean, a / (a + b), tolerance = 1e-10)
  expect_equal(r1$estimates$p_control$sd, sqrt(a * b / ((a + b)^2 * (a + b + 1))), tolerance = 1e-10)
  expect_equal(c(r1$estimates$p_control$interval$lower, r1$estimates$p_control$interval$upper), qbeta(c(0.025, 0.975), a, b), tolerance = 1e-8)
  # external controls made ~90% responders: theta_h is far from the current 22 / 50, R explodes and w is ~ 0
  hist <- function(df) df$source == "historical"
  conflict <- modified_dataset(ds, function(df) { df$outcome[hist(df)] <- as.integer(seq_len(sum(hist(df))) %% 10 != 0); df },
                               function(d, df) { d$historical[[1]]$x <- sum(df$outcome[hist(df)]); d })
  r0 <- run_configuration(ps_sam_env(list(delta = 0.4), rules = rules), conflict)
  nb <- run_configuration(anchor_env("NO_BORROW", example_estimand()), conflict)
  expect_lt(r0$borrowing$weight$value, 1e-10)
  for (k in c("mean", "sd", "median")) expect_equal(r0$estimates$p_control[[k]], nb$estimates$p_control[[k]], tolerance = 1e-10)
  expect_equal(r0$estimates$p_control$interval[c("lower", "upper")], nb$estimates$p_control$interval[c("lower", "upper")], tolerance = 1e-8)
  expect_lt(r0$borrowing$comparison$borrowed_fraction, 1e-6)
  # continuous: external outcomes shifted by 20 current-control SDs (w = 0), and a delta of 1000 SDs (w = 1)
  dc <- load_ds("synthetic_pscl_continuous_imbalanced_v1"); s0 <- 100 * dc$current$control$sd; est <- normal_estimand(0, s0)
  sh <- 20 * dc$current$control$sd
  far <- modified_dataset(dc, function(df) { df$outcome[hist(df)] <- df$outcome[hist(df)] + sh; df },
                          function(d, df) { d$historical[[1]]$mean <- mean(df$outcome[hist(df)]); d })
  c0 <- run_configuration(ps_sam_env(list(delta = 0.2 * dc$current$control$sd, nf_prior = list(mean = 0, sd = s0)), est), far)
  nbc <- run_configuration(anchor_env("NO_BORROW", est), far)
  expect_lt(c0$borrowing$weight$value, 1e-12)
  yf <- read_participant_level(far); yf <- yf$outcome[yf$source == "current" & yf$arm == "control"]
  up0 <- normal_update(0, s0, mean(yf), sd(yf) / sqrt(length(yf)))
  expect_equal(c(c0$estimates$mean_control$mean, c0$estimates$mean_control$sd), c(up0$mean, up0$sd), tolerance = 1e-10)
  # NO_BORROW reads the aggregate view, whose mean is rounded to 10 significant digits in this example
  for (k in c("mean", "sd")) expect_equal(c0$estimates$mean_control[[k]], nbc$estimates$mean_control[[k]], tolerance = 1e-8)
  # with the default unit-information vague component, w = 0 is the update of N(theta_h, s*^2): about one external
  # patient's worth stays in the prior, so it is not NO_BORROW
  cu <- run_configuration(ps_sam_env(list(delta = 0.2 * dc$current$control$sd), est), far)
  expect_lt(cu$borrowing$weight$value, 1e-12)
  nfu <- normal_matrix(cu$borrowing$control_prior_mixture)[2:3, 2]
  upu <- normal_update(nfu[1], nfu[2], mean(yf), sd(yf) / sqrt(length(yf)))
  expect_equal(c(cu$estimates$mean_control$mean, cu$estimates$mean_control$sd), c(upu$mean, upu$sd), tolerance = 1e-10)
  expect_gt(abs(cu$estimates$mean_control$mean - up0$mean), 1e-3)
  c1 <- run_configuration(ps_sam_env(list(delta = 1000 * dc$current$control$sd), est), dc)
  expect_equal(c1$borrowing$weight$value, 1)
  rc <- recompute_ps_prior(dc); yc <- rc$yc
  up <- normal_update(rc$normal[1], rc$normal[2], mean(yc), sd(yc) / sqrt(length(yc)))
  expect_equal(c(c1$estimates$mean_control$mean, c1$estimates$mean_control$sd), c(up$mean, up$sd), tolerance = 1e-10)
})

test_that("the SAM weight falls under conflict the covariates do not explain and stays high when they do", {
  w <- function(name) run_configuration(ps_sam_env(list(delta = 0.15)), load_ds(sprintf("synthetic_pscl_%s_v1", name)))$borrowing$weight$value
  expect_gt(w("imbalanced"), 0.8)        # measured imbalance only: the PS weights remove it
  expect_lt(w("imbalanced_drift"), 0.2)  # external outcomes drift beyond the covariates
  expect_lt(w("imbalanced_drift_neg"), 0.2)
})

test_that("PS diagnostics: trimming, Kish ESS, SMDs before / after trimming / after weighting, histogram, flags", {
  ds <- load_ds("synthetic_pscl_imbalanced_v1"); ref <- recompute_ps_prior(ds)
  r <- run_configuration(ps_sam_env(list(delta = 0.2)), ds)
  dg <- r$borrowing$ps_diagnostics
  expect_true(all(c("ps_model", "trimming", "weighting", "informative_prior", "smd", "ps_histogram", "thresholds") %in% names(dg)))
  h <- dg$ps_histogram
  expect_equal(c(sum(h$current_control), sum(h$external_retained), sum(h$external_trimmed)), c(50, 160, 140))
  expect_equal(h$trim, c(0.1, 0.9))
  expect_equal(dg$trimming$n_trimmed_below + dg$trimming$n_trimmed_above, dg$trimming$n_trimmed)
  expect_equal(dg$trimming$n_current_control_outside, sum(ref$G == 1 & (ref$e < 0.1 | ref$e > 0.9)))
  # SMD of x1 by hand: before, after trimming, after PS weighting (pooled SD of the untrimmed groups)
  x1 <- ref$ctl$x1; cc <- ref$G == 1; ex <- ref$G == 0
  s <- sqrt((var(x1[cc]) + var(x1[ex])) / 2)
  row <- dg$smd$rows[[1]]
  expect_equal(row$covariate, "x1")
  expect_equal(row$before, (mean(x1[ex]) - mean(x1[cc])) / s, tolerance = 1e-12)
  expect_equal(row$after_trimming, (mean(x1[ref$keep]) - mean(x1[cc])) / s, tolerance = 1e-12)
  expect_equal(row$after_weighting, (sum(ref$w * x1[ref$keep]) / sum(ref$w) - mean(x1[cc])) / s, tolerance = 1e-12)
  expect_true(any(grepl("140 of 300 external controls trimmed", r$warnings)))
  expect_true(any(grepl("poor overlap: 47%", r$warnings)))
  # with almost no trimming (all 300 kept) the odds weights balance the covariates
  r2 <- run_configuration(ps_sam_env(list(delta = 0.2, trim = list(0.01, 0.99))), ds)
  expect_equal(r2$borrowing$ps_diagnostics$trimming$n_trimmed, 0)
  expect_lt(max(abs(vapply(r2$borrowing$ps_diagnostics$smd$rows, `[[`, 0, "after_weighting"))), 0.1)
  expect_false(any(grepl("residual imbalance|trimmed", r2$warnings)))
  # common currency: the comparison block is computed from the PS-SAM mixture
  cmp <- r$borrowing$comparison
  expect_true(cmp$borrowed_fraction > 0 && cmp$borrowed_fraction < 1)
  M <- beta_matrix(r$borrowing$control_prior_mixture)
  expect_equal(cmp$prior_ess_elir, unname(RBesT::ess(RBesT::mixbeta(M[, 1], M[, 2]), method = "elir")), tolerance = 1e-10)
})

test_that("PS-SAM refuses aggregate data, a missing delta and bad trims; all-0 external outcomes give a proper prior", {
  ds <- load_ds("synthetic_pscl_imbalanced_v1")
  agg <- ds; agg$participant_level <- NULL
  expect_match(run_configuration(ps_sam_env(list(delta = 0.2)), agg)$error, "requires participant-level records")
  expect_match(run_configuration(ps_sam_env(list()), ds)$error, "requires params\\$delta")
  expect_match(run_configuration(ps_sam_env(list(delta = 0.2, trim = list(0.9, 0.1))), ds)$error, "trim must be")
  expect_match(run_configuration(ps_sam_env(list(delta = 0.2, trim = list(0.95, 1))), ds)$error, "no external control has a propensity score inside trim")
  # retained external controls all non-responders: with the paper's initial Beta(1, 1) the prior is Beta(1, 1 + n*)
  none <- modified_dataset(ds, function(df) { df$outcome[df$source == "historical"] <- 0L; df }, function(d, df) { d$historical[[1]]$x <- 0; d })
  rn <- run_configuration(ps_sam_env(list(delta = 0.2)), none)
  expect_equal(rn$status, "ok")
  ref0 <- recompute_ps_prior(none)
  expect_equal(c(rn$borrowing$control_prior_mixture[[1]]$a, rn$borrowing$control_prior_mixture[[1]]$b), c(1, 1 + ref0$nstar), tolerance = 1e-10)
  expect_true(all(vapply(rn$borrowing$prior_ess, function(e) e$value >= 0, logical(1))))   # a failed (negative) ELIR is left out
  expect_true(is.null(rn$borrowing$comparison$prior_ess_elir) || rn$borrowing$comparison$prior_ess_elir >= 0)   # also in the comparison block
  # all responders: the engine builds Beta(1 + n*, 1) itself (rounding could make the package's zero shape negative)
  all1 <- modified_dataset(ds, function(df) { df$outcome[df$source == "historical"] <- 1L; df }, function(d, df) { d$historical[[1]]$x <- d$historical[[1]]$n; d })
  r1 <- run_configuration(ps_sam_env(list(delta = 0.2)), all1)
  expect_equal(r1$status, "ok")
  ref1 <- recompute_ps_prior(all1)
  expect_equal(c(r1$borrowing$control_prior_mixture[[1]]$a, r1$borrowing$control_prior_mixture[[1]]$b), c(1 + ref1$nstar, 1), tolerance = 1e-10)
  expect_false(any(grepl("differs from the engine's", r1$warnings)))
  # all-0 external controls and 1,200 current controls, 80% responders: every binomial probability in SAM_weight underflows
  # (0 / 0, NaN); the weight comes from the log-scale likelihood ratio and is ~0 instead of the fit failing
  big <- modified_dataset(none, function(df) {
    cc <- which(df$source == "current" & df$arm == "control")
    extra <- df[rep(cc, 19), ]; extra$id <- paste0(extra$id, "_r", seq_len(nrow(extra)))
    df <- rbind(df, extra); cc <- which(df$source == "current" & df$arm == "control")
    df$outcome[cc] <- rep_len(c(1L, 1L, 1L, 1L, 0L), length(cc)); df
  }, function(d, df) {
    y <- df$outcome[df$source == "current" & df$arm == "control"]; d$current$control$n <- length(y); d$current$control$x <- sum(y); d
  })
  rb <- run_configuration(ps_sam_env(list(delta = 0.15)), big)
  expect_equal(rb$status, "ok", info = rb$error)
  expect_lt(rb$borrowing$weight$value, 1e-12)
  expect_true(any(grepl("SAM_weight gave NaN", rb$warnings)))
  # weight near 1: 88 equally weighted external non-responders (Beta(1, 89), theta_h = 1/90), 270 of 774 current controls,
  # delta 0.9. SAMprior gives exactly 1, which drops the vague component (control mean 0.314); the log-scale weight is
  # 0.999999999975 and its complement, kept separately, still moves the posterior to about 0.349
  bw <- ps_sam_binary_weight(1 / 90, 0.9, 270, 774)
  expect_equal(suppressMessages(SAMprior::SAM_weight(if.prior = RBesT::mixbeta(c(1, 1, 89)), theta.h = 1 / 90, delta = 0.9, n = 774, r = 270)), 1)
  expect_lt(bw$w, 1); expect_gt(bw$w_c, 1e-12); expect_equal(bw$w + bw$w_c, 1)
  post_mean <- function(wt) { p <- RBesT::postmix(RBesT::mixcombine(RBesT::mixbeta(c(1, 1, 89)), RBesT::mixbeta(c(1, 1, 1)), weight = wt), n = 774, r = 270); sum(p[1, ] * p[2, ] / (p[2, ] + p[3, ])) }
  expect_equal(post_mean(c(1, 0)), 0.314, tolerance = 3e-3)
  expect_equal(post_mean(c(bw$w, bw$w_c)), 0.349, tolerance = 2e-3)
  # w rounds to exactly 1 while its complement does not (theta_h 1/90, delta 0.9, 382 of 1,100): the vague component keeps a
  # nonzero weight and the posterior differs from the informative-only one
  b1 <- ps_sam_binary_weight(1 / 90, 0.9, 382, 1100)
  expect_identical(b1$w, 1); expect_gt(b1$w_c, 0)
  mix1 <- RBesT::mixcombine(RBesT::mixbeta(c(1, 1, 89)), RBesT::mixbeta(c(1, 1, 1)), weight = c(b1$w, b1$w_c))
  expect_gt(mix1[1, 2], 0)
  pm1 <- function(wt) { p <- RBesT::postmix(RBesT::mixcombine(RBesT::mixbeta(c(1, 1, 89)), RBesT::mixbeta(c(1, 1, 1)), weight = wt), n = 1100, r = 382); sum(p[1, ] * p[2, ] / (p[2, ] + p[3, ])) }
  expect_gt(abs(pm1(c(b1$w, b1$w_c)) - pm1(c(1, 0))), 1e-6)   # about 8e-6
  # the same case through the engine: identical covariates give the 88 external controls equal weights
  near1 <- modified_dataset(none, function(df) {
    ext <- which(df$source == "historical"); df <- df[-ext[-(1:88)], ]; ext <- which(df$source == "historical")
    for (v in c("x1", "x2", "x3", "x4")) df[[v]][ext] <- df[[v]][ext[1]]
    cc <- which(df$source == "current" & df$arm == "control")
    extra <- df[rep(cc, length.out = 774 - length(cc)), ]; extra$id <- paste0(extra$id, "_r", seq_len(nrow(extra)))
    df <- rbind(df, extra); cc <- which(df$source == "current" & df$arm == "control")
    df$outcome[cc] <- c(rep(1L, 270), rep(0L, 774 - 270)); df
  }, function(d, df) {
    d$historical[[1]]$n <- 88; d$historical[[1]]$x <- 0; d$current$control$n <- 774; d$current$control$x <- 270; d
  })
  r9 <- run_configuration(ps_sam_env(list(delta = 0.9, trim = list(0.001, 0.999))), near1)
  expect_equal(r9$status, "ok", info = r9$error)
  expect_equal(r9$borrowing$conflict_diagnostics$kish_ess, 88, tolerance = 1e-8)
  expect_equal(r9$borrowing$weight$value, bw$w, tolerance = 1e-12)
  expect_equal(r9$estimates$p_control$mean, post_mean(c(bw$w, bw$w_c)), tolerance = 1e-8)
  expect_equal(r9$estimates$p_control$mean, 0.349, tolerance = 2e-3)
  off <- modified_dataset(ds, edit_dataset = function(d, df) { d$historical[[1]]$x <- d$historical[[1]]$x + 1; d })
  expect_match(run_configuration(ps_sam_env(list(delta = 0.2)), off)$error, "aggregate view")
  dc <- load_ds("synthetic_pscl_continuous_imbalanced_v1")
  expect_match(run_configuration(ps_sam_env(list(delta = -1), normal_estimand()), dc)$error, "delta must be > 0")
  expect_match(run_configuration(ps_sam_env(list(), normal_estimand()), dc)$error, "requires params\\$delta.*outcome units")
  expect_equal(run_configuration(ps_sam_env(list(delta = 1.5), example_estimand()), dc)$status, "failed")   # Beta priors on a continuous endpoint
  # a saved PS_SAM 1.0 / 1.1 analysis is not silently rerun with the 1.2 priors
  for (v in c("1.0", "1.1")) {
    env <- ps_sam_env(list(delta = 0.2)); env$method_version <- v
    r <- run_configuration(env, ds)
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("PS_SAM %s analysis .*commit 4693aaf", v))
  }
})

test_that("more current than external controls: MatchIt's matching warning is not passed on, the weights are unchanged", {
  ds <- load_ds("synthetic_pscl_imbalanced_v1")
  few <- modified_dataset(ds, function(df) df[df$source == "current" | seq_len(nrow(df)) %in% which(df$source == "historical")[1:40], ],
                          function(d, df) { h <- df$source == "historical"; d$historical[[1]]$n <- sum(h); d$historical[[1]]$x <- sum(df$outcome[h]); d })
  r <- run_configuration(ps_sam_env(list(delta = 0.2, trim = list(0.01, 0.99))), few)
  expect_equal(r$status, "ok")
  expect_false(any(grepl("Fewer control units", r$warnings)))
  ref <- recompute_ps_prior(few, c(0.01, 0.99))
  expect_equal(c(r$borrowing$control_prior_mixture[[1]]$a, r$borrowing$control_prior_mixture[[1]]$b), ref$beta + 1, tolerance = 1e-10)
})
