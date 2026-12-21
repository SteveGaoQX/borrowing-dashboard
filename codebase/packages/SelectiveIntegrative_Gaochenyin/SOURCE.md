# SelectiveIntegrative_Gaochenyin — vendored snapshot

- Upstream: https://github.com/Gaochenyin/SelectiveIntegrative.git
- Commit: `c126485dda959982198b3deb93487e1a0a24350f` (2025-05-14)
- Kind: R package; package `SelectiveIntegrative` version 2.0
- License (DESCRIPTION): MIT + file LICENSE
- Snapshot taken: 2026-11-16 by scripts/vendor_packages.py from borrowing_review/src/SelectiveIntegrative_Gaochenyin
- Scope: kept; used by review rows: B10
- Role: srEC / srEC_Surv, the authors' repository (Gaochenyin, version 2.0): continuous and survival; the code B10 runs (added 2026-11-15)
- Files copied: 12 (0.1 MB). Excluded: `.git`, `.github`, pkgdown / rendered-doc / figure / presentation directories, compiled objects and executables, SAS datasets, and files above 1.5 MB.

Do not edit files inside this folder: it is a snapshot. Fixes go into engines/ or codebase/methods/<row>/ with a note here.

**Local change, version 2.0.1 (Steve, 2026-12-20).** `R/srEC_Surv.R`: the 10 `predict(<coxph>, type = 'risk')` calls
get `reference = 'zero'`, the reference of the `basehaz(centered = FALSE)` they are multiplied with (upstream's
`predict` centres at the sample mean, so the survival curves and the selection depended on where the covariates are zero:
on one dataset, x1 + 60 changed the external controls kept from 232 to 1). `DESCRIPTION`: Version 2.0 -> 2.0.1. Each
changed line ends with `# Studio 2.0.1`. Nothing else is changed; the time-unit dependence of the augmentation term is
handled in `engines/R/34_engine_srec.R` (codebase/methods/B10_srec/README.md).

Applied by scripts/vendor_packages.py from `scripts/vendor_patches/SelectiveIntegrative_Gaochenyin.patch` on every
snapshot (a refresh with --force re-applies it, and stops if it no longer applies).

Note (Sijia, 2026-11-15): cloned directly from GitHub into a temporary folder (not through borrowing_review/fetch_sources.sh), then copied by `vendor_packages.snapshot()`; the row was added to INDEX.csv by hand because `vendor_packages.py --only` rewrites INDEX.csv with the selected entries only. The R code is identical to `codebase/methods/B10_srec/code/Gaochenyin_SelectiveIntegrative-main/R/`.
