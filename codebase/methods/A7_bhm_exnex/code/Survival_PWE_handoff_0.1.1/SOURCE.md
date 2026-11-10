# Source and implementation provenance

## Scientific reference
Roychoudhury, S. and Neuenschwander, B. (2020), Bayesian borrowing of historical survival data; referenced manuscript: https://arxiv.org/abs/1908.07265 . The local implementation follows the piecewise exponential hierarchy and the appendix-based Fiocco settings retained in the project's reproduction code. 
## Code lineage
This is project-written R/JAGS development code, not an official author-maintained package. The original working core is preserved at `code/survborrowpaper/inst/reference/original_core.R.txt`. Computational core: `R/00_paper_core.R`; public data/fit API: `R/10_api.R`; standalone JSON adapter: `R/20_engine.R`; Fiocco helpers: `R/30_fiocco.R`; package-check declarations: `R/99_globals.R`. See `inst/CORE_PROVENANCE.txt` for the earlier preservation note. A formal upstream author-code repository revision has not been established; no invented upstream commit is claimed.

- Package release: survborrowpaper 0.1.1, development handoff.
- MAP computes the exchangeable joint MAC model. Equivalence to sequential MAP updating requires identical hierarchy and hyperpriors.
- API RMAP computes interval-specific EXNEX, with a target indicator per interval, not a global-mixture model.
- No AFT/hdbayes implementation is included.

## Data
Fiocco: 10 studies by 12 intervals, with events and person-year exposures explicitly stored in `fiocco_example_data()`. Target is study 10. These are summary data, not reconstructed IPD.

Lung: public CSV mirror https://vincentarelbundock.github.io/Rdatasets/csv/survival/cancer.csv ; variable definitions https://www.stat.ethz.ch/R-manual/R-devel/library/survival/html/lung.html . Downloaded CSV observations were checked against survival::lung in the previous execution. One missing center excluded; center 1 used only as a demonstration target. Centers within one study are not genuine historical trials.

Smoke: included synthetic individual records from the package's example directory, explicitly labeled synthetic. They demonstrate execution, not population-level statistical validation.
