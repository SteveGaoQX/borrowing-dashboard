# A4 survival: zero_current_events

Five posterior means agree with independent three-dimensional Gaussian quadrature within six quantity-specific Monte Carlo standard errors plus 1e-6. See `input.json`, `params.json`, `expected.json`, and `actual.json`. This is a fixed-tau, one-interval synthetic check; not a paper reproduction.

Reproduce: `Rscript -e 'testthat::test_dir("tests/testthat", filter="survival-commensurate", reporter="summary", stop_on_failure=TRUE)'` from `engines/` with `DYNBORROW_LOCAL_STAN=1`. On Windows see the parent runs README for compiler flags. Numerical reference: `python codebase/methods/A4_commensurate/code/survival_validation/reference.py 160`.

Full validation runner (from repository root): `Rscript codebase/methods/A4_commensurate/code/survival_validation/run.R`. See parent README for prerequisites.
