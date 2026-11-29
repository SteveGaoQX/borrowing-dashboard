# Test-only access to the unchanged December 2023 supplement. No engine here.
# Compare matching components, not the whole pipeline: the in-house censoring
# partition, imputation and calibration policy differ from the published driver.
b5_authors_references <- function(directory) {
  assignment <- function(e, name) is.call(e) && identical(e[[1]], as.name("<-")) &&
    is.symbol(e[[2]]) && identical(as.character(e[[2]]), name)
  cfg <- parse(file.path(directory, "01B-config-output-containers.R"))
  env <- new.env(parent = globalenv())
  for (name in c("rotate3", "g")) {
    found <- Filter(function(e) assignment(e, name), as.list(cfg))
    stopifnot(length(found) == 1L)
    eval(found[[1]], envir = env)
  }
  # Execute the authors' three KDE/scoring statements verbatim, using fixed
  # predictive draws. The simulated times are supplied by the validation harness.
  lines <- readLines(file.path(directory, "02-full-sims.R"), warn = FALSE)
  start <- grep("^[[:space:]]*fhat_outer[[:space:]]*<-[[:space:]]*kde\\(log\\(y.h.pred\\)\\)", lines)
  stopifnot(length(start) == 1L)
  score <- parse(text = lines[start + 0:2])
  env$box <- function(y, observed) {
    e <- new.env(parent = globalenv())
    e$kde <- ks::kde; e$y.h.pred <- y
    e$sim.split.h <- data.frame(expo = observed)
    e$i <- 1L; e$idx_a0 <- 1L; e$box.p.log <- matrix(NA_real_, 1L, 1L)
    for (expr in score) eval(expr, envir = e)
    unname(e$box.p.log[1, 1])
  }
  # Use the original formula assignment and final weighted-GLM call. DGP, Stan,
  # files, result containers and the authors' global environment are not run.
  initial <- parse(file.path(directory, "02A1-fit-initial-models.R"))
  formula <- Filter(function(e) assignment(e, "formula2"), as.list(initial))
  stopifnot(length(formula) == 1L)
  calls <- list()
  walk <- function(e) {
    if (missing(e) || !is.call(e)) return(invisible(NULL))
    if (assignment(e, "sim.poisson") && is.call(e[[3]]) &&
        identical(e[[3]][[1]], as.name("glm")) &&
        identical(e[[3]][[2]], as.name("formula2")))
      calls[[length(calls) + 1L]] <<- e
    for (part in as.list(e)[-1]) walk(part)
  }
  for (expr in parse(file.path(directory, "02-full-sims.R"))) walk(expr)
  stopifnot(length(calls) == 1L)
  final <- calls[[1]]
  env$weighted_fit <- function(rows, weights, covariates) {
    e <- new.env(parent = globalenv())
    e$cov.names <- covariates; e$glm <- stats::glm
    e$sim.split <- rows
    e$sim.split$nu <- rows$event; e$sim.split$treat <- rows$Z
    e$wts <- weights
    eval(formula[[1]], envir = e)
    eval(final, envir = e)
    e$sim.poisson
  }
  env
}
