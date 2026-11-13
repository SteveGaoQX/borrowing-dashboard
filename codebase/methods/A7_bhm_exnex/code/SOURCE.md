# Source of the code in this folder

`Survival_PWE_handoff_0.1.1/` is Jiayue's delivery (GitHub `zjy3535`): the zip `Survival_PWE_MAP-rMAP_0.1.1.zip` that Steve
received on 2026-10-27 (SHA-256 `2761dd0771807d56b0f6f4506ea12552423a3b6193c52b09ff3516088ad2d09c`), copied here on
2026-11-10 without its macOS metadata (`__MACOSX/`, `.DS_Store`) and otherwise unchanged. Start with its `README.md` and
`SOURCE.md`. Its `MANIFEST.json` lists every file with a SHA-256: 79 of the 82 match; `README.md`, `SOURCE.md` and
the Chinese-language handoff note (original filename retained in the archived baseline) were edited after she wrote the manifest (they are shorter than it says).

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


## Jiayue binary / continuous validation, 2026-11-13

The new code/jiayue_validation scripts were written for this task with Codex; they call OncoBayes2 0.10.0, bhmbasket1.1.0, RBesT1.12.0, hdbayes0.2.0 and historicalborrow1.1.1. Package descriptions/source snapshots and the seven verified Git blob SHAs are in jiayue_validation/reference/. Paper Table I/III numbers were read from Wiley full HTML; priors were transcribed from the archived bhmbasket vignette, not an independently obtained full appendix.

The bhmbasket-generated JAGS model is unchanged, sampled directly to preserve chain identity. Onco marginal EX probabilities were reconstructed from the same sampled intercept mixture when native beta_EX_prob was absent; the prior weight was never used as a substitute. A separate native Onco run supplies beta_EX_prob for the defect cross-check. exnexstan source is unchanged: corrected probabilities are postprocessing only, and 17/4 divergent transitions remain disclosed.

hdbayes has a local single-element vector serialization wrapper (no prior/model change). historicalborrow empty-design failure is preserved; native API uses a fully missing auxiliary row with proper nuisance prior, checked against a zero-column JAGS repair. No observed response was invented. Independent binary logit-normal integration, known-sigma Gaussian tau quadrature, and matched JAGS references were written locally. See runs/4/MODEL_MAPPING.md.

Directory adaptation only: common.R resolves an explicit ignored replay workspace instead of the original development directory; CmdStan is supplied via T3_CMDSTAN or the configured cmdstanr path. No numerical method, prior, seed or tolerance changed. The source snapshots retain their original language and blob hashes. This GitHub-sized package omits chains, raw Stan CSV and installed libraries; the separately retained full selected-draw archive supports replay. Code fits can be regenerated with --refit. Upstream snapshots, CHECKLIST and platform register were not edited.
