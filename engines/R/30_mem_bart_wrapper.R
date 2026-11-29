# B8 (MEM + BART, Boatman, Vock & Koopmeiners 2021; borrowr 0.2.0, CRAN 2020-12): input checks in front of
# borrowr::pate(). Three inputs break the package; they are refused here with a message that says why, before the
# package is called (codebase/methods/B8_mem_bart/README.md, "Code facts"):
#  - estimator "bayesian_lm": a source in which a column of the design matrix other than the intercept does not vary
#    (a supplemental source with external controls only, i.e. the hybrid-control design, or a covariate that is
#    constant within a source). bayes_lm() fits each source separately, the standardisation that handles the singular
#    design divides by an SD of 0, and lm() stops with "0 (non-NA) cases".
#  - estimator "BART": a source in which some predictor does not vary and at most one predictor varies (for example a
#    controls-only source with one covariate). bartModelMatrix() drops the constant columns and the single column left
#    loses its matrix shape: "'dimnames' applied to non-array". With no varying predictor left (treatment-only formula
#    and a controls-only source) the compiled sampler gets zero columns and R aborts (segmentation fault).
# Predictors are the variables on the right-hand side of the formula (BART) or the columns of model.matrix (bayesian_lm),
# as pate() builds them; rows with a missing value in a used variable are dropped first, as pate() does.

mem_bart_input_problem <- function(formula, data, src_var, trt_var, estimator = c("BART", "bayesian_lm")) {
  estimator <- match.arg(estimator)
  vars <- unique(c(all.vars(formula), src_var, trt_var))
  miss <- setdiff(vars, names(data))
  if (length(miss)) return(sprintf("columns not in the data: %s", paste(miss, collapse = ", ")))
  data <- data[stats::complete.cases(data[, vars, drop = FALSE]), , drop = FALSE]
  src <- as.character(data[[src_var]])
  constant <- function(x) length(unique(x)) <= 1
  for (s in unique(src)) {
    ds <- data[src == s, , drop = FALSE]
    if (estimator == "bayesian_lm") {
      X <- stats::model.matrix(formula, ds)
      flat <- setdiff(colnames(X)[apply(X, 2, constant)], "(Intercept)")
      if (length(flat))
        return(sprintf(paste("estimator 'bayesian_lm' cannot use source '%s': %s does not vary within it (borrowr fits",
                             "each source separately and stops with \"0 (non-NA) cases\"). A source of external controls",
                             "only needs estimator 'BART' with at least two covariates."),
                       s, paste(sprintf("'%s'", flat), collapse = ", ")))
    } else {
      pred <- all.vars(formula[[3]])
      flat <- pred[vapply(pred, function(v) constant(ds[[v]]), TRUE)]
      if (length(flat) && length(pred) - length(flat) <= 1)
        return(sprintf(paste("estimator 'BART' cannot use source '%s': %s does not vary within it and %s left to",
                             "split on (borrowr drops constant columns; with one column left it stops with \"'dimnames'",
                             "applied to non-array\", with none R aborts). Add covariates so that at least two vary in",
                             "every source."),
                       s, paste(sprintf("'%s'", flat), collapse = ", "),
                       if (length(pred) - length(flat) == 1) "only one predictor is" else "no predictor is"))
    }
  }
  NULL
}

# borrowr::pate() behind the checks above; every other argument is passed through unchanged.
mem_bart_pate <- function(formula, data, src_var, primary_source, trt_var, estimator = c("BART", "bayesian_lm"), ...) {
  estimator <- match.arg(estimator)
  if (!requireNamespace("borrowr", quietly = TRUE)) stop("MEM + BART needs the R package borrowr (CRAN 0.2.0)", call. = FALSE)
  problem <- mem_bart_input_problem(formula, data, src_var, trt_var, estimator)
  if (!is.null(problem)) stop(problem, call. = FALSE)
  borrowr::pate(formula, estimator = estimator, data = data, src_var = src_var, primary_source = primary_source,
                trt_var = trt_var, ...)
}
