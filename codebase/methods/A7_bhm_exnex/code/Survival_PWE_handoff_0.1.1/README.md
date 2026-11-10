# Survival PWE handoff — survborrowpaper 0.1.1

Local review handoff, 2026-10-27. 
## What is implemented
A piecewise exponential (PWE) survival model with target-only STRAT, exchangeable MAP updating via a MAC joint hierarchical fit, and interval-specific EXNEX. The API name `RMAP` denotes this EXNEX implementation. 
## Install and run
Install system JAGS 4 or later, and R dependencies `rjags`, `coda`, `jsonlite`, `digest`. In R, from this extracted folder:

```r
install.packages(c('rjags','coda','jsonlite','digest'))
install.packages('code/survborrowpaper_0.1.1.tar.gz', repos=NULL, type='source')
library(survborrowpaper)
packageVersion('survborrowpaper')
```

For examples, set the working directory to `examples/`, then run ONE script:

```r
source('01_Fiocco_package_demo_EN.R')
# OR
source('02_Lung_IPD_package_demo_EN.R')
```

Both scripts run long MCMC fits and save their outputs. Fiocco data are embedded in the installed package. The lung CSV is included. All example comments and accompanying instructions are in English. The included lung script additionally uses the R `survival` package for a source-data cross-check.

For repeatable JSON smoke runs, set the working directory back to the handoff root and run:

```r
source('verification/run_smoke.R')
```

Or use `Rscript --vanilla verification/run_smoke.R`. Output is under `verification/smoke/`. The exact fresh-session test used a newly installed package library on the same host; installed dependency libraries remained available. This is NOT an independent-machine/container test.

## Where to look
- `code/survborrowpaper/`: readable package source, documentation, tests, embedded models and reference material.
- `code/survborrowpaper_0.1.1.tar.gz`: installable source package.
- `code/survival_general.R`: alternative single-file route; do not load it on top of the installed package route.
- `SOURCE.md`: statistical/code provenance and unresolved questions.
- `status.json`: local handoff status proposal, NOT the dashboard's accepted schema.
- `verification/smoke/smoke_result.json`: freshly generated MAP result; separate RMAP and STRAT results accompany it.
- `verification/fiocco_previous_run/`: earlier extended Fiocco run from the 0.1.1 delivery, not rerun during this handoff.
- `verification/lung_previous_run/`: earlier lung run and software environment; not rerun during this handoff.
- `docs/`: earlier interface and verification notes, preserved as historical records.
- `MANIFEST.json`: file sizes and SHA-256 checksums, excluding itself.

