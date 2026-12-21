# Source the engine files so tests run without installing the package.
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
Sys.setenv(BORROWENGINES_ROOT = root)
if (!requireNamespace("jsonlite", quietly = TRUE) && file.exists(file.path(root, "renv", "activate.R"))) {
  Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R"))
}
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

example_dataset <- function(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 30),
                                        list(study_id = "H2", arm = "control", n = 80, x = 20)),
                            xt = 30, nt = 60, xc = 9, nc = 30) {
  list(schema_version = "0.1", dataset_id = "test", endpoint = list(type = "binary", name = "response"),
       design = list(arms = 2, randomized = TRUE),
       current = list(treatment = list(n = nt, x = xt), control = list(n = nc, x = xc)),
       historical = hist, provenance = list(source = "synthetic", created_at = "2026-10-17"))
}
example_estimand <- function() list(quantities = list("p_control", "p_treatment", "risk_difference"),
                                    treatment_prior = list(dist = "beta", a = 1, b = 1),
                                    control_vague_prior = list(dist = "beta", a = 1, b = 1))
example_execution <- function(seed = 1, n_draws = 20000) list(seed = seed, n_draws = n_draws, credible_level = 0.95)
# The anchors' closed form (engine analytic), which these tests check; their default engine since NO_BORROW / FULL_POOL
# 2.0, hdbayes, has its own tests (test-power-prior-hdbayes.R, test-survival-power-prior-hdbayes.R).
closed_form_anchor <- function(method_id, params = list())
  if (method_id %in% c("NO_BORROW", "FULL_POOL") && is.null(params$engine)) c(params, list(engine = "analytic")) else params
