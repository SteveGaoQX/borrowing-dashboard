# Corner cases are warned, not refused: a fit that clearly did not converge keeps its numbers, and its first warning says
# they are not reliable (05_wrapper_helpers.R unreliable_fit_warning; 90_run.R lead_warnings_first).

test_that("unreliable_fit_warning: max Rhat above 1.1 or divergences in more than 1% of draws", {
  ok <- list(max_rhat = 1.02, divergent_transitions = 3L, draws_retained = 4000L)
  expect_length(unreliable_fit_warning(ok), 0)
  expect_length(unreliable_fit_warning(utils::modifyList(ok, list(max_rhat = 1.09))), 0)
  w <- unreliable_fit_warning(utils::modifyList(ok, list(max_rhat = 1.77)))
  expect_match(w, "^results not reliable: .*max Rhat 1.770 > 1.1")
  expect_match(unreliable_fit_warning(utils::modifyList(ok, list(max_rhat = 1.101))), "max Rhat 1.101 > 1.1", fixed = TRUE)
  expect_length(unreliable_fit_warning(utils::modifyList(ok, list(divergent_transitions = 40L))), 0)   # exactly 1%
  w <- unreliable_fit_warning(utils::modifyList(ok, list(divergent_transitions = 2651L)))
  expect_match(w, "2651 divergent transitions in 4000 draws, more than 1%")
  expect_length(unreliable_fit_warning(list(max_rhat = 1.0, divergent_transitions = 500L)), 0)   # no draw count: Rhat only
  mw <- mcmc_warnings(list(max_rhat = 1.77, divergent_transitions = 2651L, max_treedepth_hits = 1835L, draws_retained = 4000L))
  expect_match(mw[1], "^results not reliable")
  expect_equal(mw[-1], c("max Rhat 1.770 > 1.05", "2651 divergent transitions", "1835 iterations hit max treedepth"))
})

test_that("lead_warnings_first moves the not-reliable warnings to the front and keeps the rest in order", {
  w <- c("Maximum number of iterations reached.", "strat fit: max Rhat 1.4", "borrowed events not reliable: x",
         "both current arms have 0 events: y", "results not reliable: z")
  expect_equal(lead_warnings_first(w), w[c(5, 3, 4, 1, 2)])
  expect_equal(lead_warnings_first(c("x", "the current control has 0 events: a", "results not reliable: b")),
               c("results not reliable: b", "the current control has 0 events: a", "x"))
  expect_equal(lead_warnings_first(character()), character())
  expect_equal(lead_warnings_first(c("a", "b")), c("a", "b"))
})

test_that("commensurate_zero_events_warning: binary with both current arms at 0 events only", {
  ds <- list(endpoint = list(type = "binary"), current = list(control = list(n = 30, x = 0), treatment = list(n = 30, x = 0)))
  expect_match(commensurate_zero_events_warning(ds), "^both current arms have 0 events")
  expect_match(commensurate_zero_events_warning(ds), "weakly identified.*prior sensitivity")
  ds$current$treatment$x <- 1
  expect_length(commensurate_zero_events_warning(ds), 0)
})

test_that("SURV_EXNEX: an unconverged MAP fit leads only when its draws set the NEX centres; one chain has no R-hat", {
  bad <- list(max_rhat = 1.4, min_ess = 50); good <- list(max_rhat = 1.01, min_ess = 2000)
  expect_length(surv_exnex_map_warning(NULL, TRUE), 0)
  expect_length(surv_exnex_map_warning(good, TRUE), 0)
  expect_match(surv_exnex_map_warning(bad, TRUE), "^results not reliable: the default NEX centres come from the MAP prior fit")
  w <- surv_exnex_map_warning(bad, FALSE)
  expect_match(w, "^the MAP prior fit did not converge .*the estimates do not use it")
  expect_equal(lead_warnings_first(c("x", w)), c("x", w))                            # not moved to the front
  expect_match(surv_exnex_fit_stat(list(max_rhat = -Inf, min_ess = 80)), "max Rhat not available \\(one chain\\)")
  # nex_mean given and every ex_probability 0: neither the prior ENE nor the prior predictive check uses the MAP draws
  w0 <- surv_exnex_map_warning(bad, FALSE, uses_map = FALSE)
  expect_match(w0, "only the MAP prior's own summaries")
  expect_false(grepl("prior ENE and the prior predictive check", w0, fixed = TRUE))
  # zero current control events: say where the NEX centres come from; "nothing is borrowed" only when they are the plan's
  expect_match(surv_exnex_zero_control_note(c(0, 0), nex_given = TRUE, one = FALSE), "centres set in the plan; nothing is borrowed with ex_probability 0")
  n1 <- surv_exnex_zero_control_note(c(0, 0), nex_given = FALSE, one = TRUE)
  expect_match(n1, "centres come from the historical data \\(the study's log\\(r / E\\)\\); nothing is borrowed beyond the NEX prior")
  expect_match(surv_exnex_zero_control_note(c(0.5, 0), nex_given = FALSE, one = FALSE), "otherwise the NEX prior .*the MAP prior means")
  expect_true(surv_exnex_unconverged(list(max_rhat = -Inf, min_ess = 80)))
  # the EXNEX and reference fits give only the borrowed events: flagged unless those are exactly 0 by construction
  dg <- list(proportional_hazards = good, exnex = bad, reference = good)
  expect_match(surv_exnex_ene_warning(dg), "^borrowed events not reliable: the exnex fit did not converge \\(exnex: max Rhat 1.400")
  expect_match(surv_exnex_ene_warning(list(exnex = bad, strat = bad)), "the exnex and strat fits did not converge")
  expect_length(surv_exnex_ene_warning(dg, exact_zero = TRUE), 0)
  expect_length(surv_exnex_ene_warning(list(exnex = good, reference = good)), 0)
})
