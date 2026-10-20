# Vendoring audit — how the platform keeps its own copy of every method's code

Prof. Xu (2026-10-19): do not depend on an upstream R package at run time; keep the code in our own code base so an
upstream change or removal cannot break us. Yao Zhao's agreement: calling the package is fine as long as a local
version is frozen. This document records what is frozen, where, and what is not.

## Three layers

| Layer | What | Where | Covers |
|---|---|---|---|
| 1. Version pins | exact package versions the engines were validated against, resolved from CRAN at install time | `engines/renv.lock` (103 packages, R 4.5.1) | every package the Mac library holds; Rockfish has its own lockfile-driven library plus hdbayes / psborrow2 / cmdstanr |
| 2. Source snapshots | upstream repositories (GitHub, or the CRAN GitHub mirror) copied without `.git`; `SOURCE.md` names URL, commit, date, version | `codebase/packages/<name>/` (45 snapshots, 66 MB) — `scripts/vendor_packages.py` | reading, grepping and auditing the code; the only copy for GitHub-only packages (StudyPrior, EBrmap, exnexstan, authors' scripts) |
| 3. Exact-version CRAN tarballs | the installable source archive of each engine package at the pinned version, SHA-256 in `MANIFEST.csv` | `codebase/packages/cran_tarballs/` — `scripts/vendor_cran_tarballs.py` | offline reinstall of the engine packages: `install.packages("codebase/packages/cran_tarballs/RBesT_1.12-0.tar.gz", repos = NULL, type = "source")` (compiled packages need the Rockfish toolchain) |

The engines call packages through `requireNamespace()` / `pkg::fun()` (`engines/R/*.R`), never through a network
fetch at run time; a run therefore only needs the library that renv built from layer 1, and layers 2–3 exist so that
library can be rebuilt without CRAN or GitHub.

## Findings of the 2026-10-19 audit

- `renv::status()` reports the project out of sync only because `cmdstanr` and `psborrow2` are referenced in
  `engines/R/19_engine_commensurate.R` but not installed on the Mac. That is by design (docs/ADR-002): both need
  CmdStan, which this Mac does not install; they run on Rockfish or on any computer with CmdStan. Nothing else is out of sync.
- Snapshot version vs. lockfile version differ for two engine packages: RBesT (snapshot 1.11-0 from the GitHub master of
  2026-08-04, lockfile 1.12-0) and psrwe (snapshot 3.2 from the author repository, lockfile 3.2-2). Layer 3 holds the
  lockfile versions; layer 2 is for reading. RBesT's GitHub tags stop at v1.9-0 and psrwe's repository has no tags, so
  the snapshots cannot be pinned to the CRAN version by tag — the tarball is the pinned artefact.
- `BayesPPDSurv` installed on the Mac as binary 1.0.5 (snapshot 1.0.4; not in the engines lockfile, smoke-test only).
- Packages whose upstream is CRAN-only (no author repository: NPP, BayesPPD, BayesPPDSurv, borrowr, psBayesborrow,
  BayesFBHborrow, powerprior, basket) are snapshotted from `github.com/cran/<pkg>`, the read-only mirror that CRAN
  maintains for every package; it survives an archival of the package.
- GitHub-only packages are installed from the snapshot (`codebase/setup_library.R`); StudyPrior needs `optimr`, archived
  on CRAN — see codebase/methods/A3a_eb_pp/README.md for how it was resolved.
- Not vendored: generic infrastructure (rstan, StanHeaders, Rcpp, jsonlite, testthat, posterior, loo). They are pinned
  in `engines/renv.lock`; CRAN's Archive keeps every version.
- Not vendored either: CmdStan itself (a compiler toolchain, not an R package). Rockfish uses CmdStan 2.40.0 with
  cmdstanr 0.9.0 (`rockfish/README.md`); any other computer that runs the CmdStan-based packages should install the same
  version (`cmdstanr::install_cmdstan(version = "2.40.0")`) and record it with the result. The snapshot freezes package
  versions, not the machine: results may come from different computers as long as the packages come from this snapshot.

## How to rebuild the library with no network

1. R 4.5.x with the usual toolchain (on Rockfish: `rockfish/env.sh`).
2. `install.packages(<tarball>, repos = NULL, type = "source")` for each file in `codebase/packages/cran_tarballs/`
   in dependency order (RBesT and psrwe need rstan; the lockfile lists every dependency version).
3. GitHub-only packages: `install.packages("codebase/packages/<name>", repos = NULL, type = "source")`.
4. `Rscript engines/exec/run.R --selftest` prints the versions the engines see.

## Refresh procedure (when a package is updated on purpose)

1. Update `engines/renv.lock` through renv (`renv::install("pkg@x.y.z"); renv::snapshot()`) and re-run the engine
   test-suite (the validation evidence in `methods.yaml` names the version it was obtained with).
2. `python3 scripts/vendor_cran_tarballs.py` (adds the new tarball; keep the old one until the register's
   validation_evidence has been re-run).
3. Re-clone the upstream repository into `stat_ai/borrowing_review/src/<name>` and run
   `python3 scripts/vendor_packages.py --force --only <name>`.
