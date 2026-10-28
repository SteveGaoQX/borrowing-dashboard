# Power prior with fixed discount a0 (reference engine, closed form).
# Control prior: Beta(a + sum(a0_h x_h), b + sum(a0_h (n_h - x_h))), then current control data added.
engine_pp_fixed_analytic <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_pp_fixed_normal(dataset, params, estimand, execution, rules))  # 22_engines_continuous.R
  if (is_survival(dataset)) return(engine_pp_fixed_survival(dataset, params, estimand, execution, rules))  # 25_survival.R
  hc <- hist_counts(dataset)
  a0 <- params$a0
  if (is.null(a0)) stop("PP_FIXED requires params$a0")
  a0 <- as.numeric(unlist(a0))
  if (any(a0 < 0 | a0 > 1)) stop("a0 must lie in [0, 1]")
  if (hc$H == 0) {
    a0 <- numeric(0)
  } else if (length(a0) == 1) {
    a0 <- rep(a0, hc$H)
  } else if (length(a0) != hc$H) stop("a0 must be a scalar or have one value per historical study")
  cp <- estimand$control_vague_prior
  a_prior <- cp$a + sum(a0 * hc$x)
  b_prior <- cp$b + sum(a0 * (hc$n - hc$x))
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  a_post <- a_prior + xc; b_post <- b_prior + nc - xc
  out <- assemble_from_control_mixture(1, a_post, b_post, dataset, estimand, execution, rules)
  out$borrowing <- list(
    prior_ess = list(list(value = a_prior + b_prior, definition = "beta_a_plus_b",
                          note = "initial Beta(a,b) plus a0-weighted historical sample size")),
    weight = list(value = if (hc$H) mean(a0) else 0, definition = "a0_fixed",
                  note = if (hc$H && length(unique(a0)) > 1) paste0("per-study a0: ", paste(sprintf("%s=%g", hc$id, a0), collapse = ", ")) else "common a0 for all historical studies"),
    prior_description = sprintf("control prior Beta(%.4g, %.4g) = Beta(%g, %g) x prod_h L_h^a0 with a0 = %s",
                                a_prior, b_prior, cp$a, cp$b, if (hc$H) paste(signif(a0, 4), collapse = ",") else "n/a"),
    control_prior_mixture = list(list(weight = 1, a = a_prior, b = b_prior, component = "power_prior")))
  out$engine <- engine_meta("analytic", "borrowengines", "engine_pp_fixed_analytic")
  out
}
