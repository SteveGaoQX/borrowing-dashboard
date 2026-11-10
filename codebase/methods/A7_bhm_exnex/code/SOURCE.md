# Source of the code in this folder

`Survival_PWE_handoff_0.1.1/` is Jiayue's delivery (GitHub `zjy3535`): the zip `Survival_PWE_MAP-rMAP_0.1.1.zip` that Steve
received on 2026-10-27 (SHA-256 `2761dd0771807d56b0f6f4506ea12552423a3b6193c52b09ff3516088ad2d09c`), copied here on
2026-11-10 without its macOS metadata (`__MACOSX/`, `.DS_Store`) and otherwise unchanged. Start with its `README.md` and
`SOURCE.md`. Its `MANIFEST.json` lists every file with a SHA-256: 79 of the 82 match; `README.md`, `SOURCE.md` and
`00_交付说明_中文.md` were edited after she wrote the manifest (they are shorter than it says).

It holds the R / JAGS package survborrowpaper 0.1.1 (source in `code/survborrowpaper/`; the built tarball, whose files
equal the source folder's apart from the fields `R CMD build` adds to `DESCRIPTION`; and the single-file copy
`code/survival_general.R`), the Fiocco and lung examples, her verification runs, and the `status.json` she
proposed for the checklist row (the checklist builder reads only `codebase/methods/*/status.json`, not this one).

The platform uses only its JAGS core: `engines/R/26_survborrowpaper_core.R` (vendored on 2026-10-27; an optional treatment
arm is the only addition) and the engine `engines/R/27_engine_surv_exnex.R`, method SURV_EXNEX. That is the interval-specific
EXNEX of Roychoudhury & Neuenschwander (2020); her package calls it RMAP. Her JSON runner (`R/20_engine.R`) and her CSV
interface are not used. The package was checked against the paper on 2026-10-27: the statistical core matches the paper and
the authors' code, and `engines/tests/testthat/test-survival-exnex.R` reproduces the journal's Table 2 through the platform
engine (`docs/design/SURVIVAL_ENDPOINT.md`).
