# A3a continuous closed-form engine

Implements Gravestock & Held (2017), Supplement A.3 equation (4), with the A.1 normal posterior: one historical study, known positive SEs and a flat initial control prior. Platform SE = SD/sqrt(n).

Formula source: https://onlinelibrary.wiley.com/action/downloadSupplement?doi=10.1002%2Fpst.1814&file=pst1814-sup-0001-Supplementary.pdf . PDF page 2, A.3 equations (3)-(4): marginal likelihood and closed-form discount. PDF page 1, A.1, last displayed formula: normal posterior mean and variance. Equation (4) is implemented in equivalent piecewise form.

All 81 reviewed inputs pass at absolute tolerance 1e-12; maximum delta error 1.9984014443252818e-15. At current mean 2.4, delta = 0.0251256281407035. Independent posterior integration errors are below 1e-9. Platform integration, result-schema and parameter tests: 23 passed.

Repository regression checks (2026-11-30):
- R suite: 2513 expectations passed, no failed expectations or errors; seven skip records for optional Stan/psborrow2 checks, and six existing quadrature warnings.
- Python suite: 560 passed, two skipped and two failed on missing example files. After the small calibration files were downloaded unchanged, its failed test passed on rerun. Final unique outcome: 561 passed, two skipped, one unresolved fixture-read failure. The remaining test, test_ladders_cover_every_setting_of_the_platform_grids, needs examples/oc_full/track_s_binary_pilot/oc_summary.csv (12,674,038 bytes). GitHub connector downloads failed and the web page returned a service error. The identical failure was reproduced against unmodified main. The full suite is therefore not all green locally.

Existing reference: codebase/methods/A3a_eb_pp/code/jiayue_continuous_validation/conflict_grid.csv (not copied). Base main: eb81b188bf6a4c71ef0472fccf5096157cf8cd35. Environment: R 4.6.1, aarch64-apple-darwin23; testthat 3.3.2; Python 3.12.14, pytest 9.2.0. Python runs use the task-local R library via R_LIBS_USER. COPYFILE_DISABLE=1 prevents macOS tar metadata from entering temporary test archives. No project dependencies were changed.

From the repository root, provide a new empty output directory:

```sh
Rscript --vanilla codebase/methods/A3a_eb_pp/runs/continuous_closed_form/check.R . /absolute/path/to/empty-output
pytest -q tests/test_eb_pp_normal.py tests/test_register_engine_parity.py tests/test_schemas_register.py
pytest -q tests
(cd engines && Rscript --vanilla -e 'testthat::test_dir("tests/testthat")')
```

This submission implements continuous calculations and platform integration.
