# Existing sources (referenced, not recopied)

Repository: SteveGaoQX/borrowing-dashboard, commit d21ccd60615657a3fed73bf8c6086b6ca0add054.

- codebase/methods/A11_discount_prior/runs/README.md, item 4: fixed-alpha PWE Gamma/exponential reference, 3 MCSE.
- codebase/packages/bayesDP/DESCRIPTION: version 1.3.8.
- codebase/packages/bayesDP/SOURCE.json pins upstream graemeleehickey/bayesDP commit 1d34726ce6b4dd50db68d16bc1060a04104b19cf. This pins the repository reference only; the final experiment ran installed CRAN bayesDP 1.3.8, whose Git commit identity is not asserted.
- codebase/packages/bayesDP/R/bdpsurvival.R, Git blob 8fb6a6f2762dda8287b91e17d4c8ad9678d44f53. posterior_survival builds a_post=a0+events, a_post0=a0+historical_events, likewise b_post/b_post0, then draws with shape a_post+alpha*a_post0 and rate b_post+alpha*b_post0.
- codebase/packages/bayesDP/R/ppexp.R, blob 6d0731c507fb259d4fb2b440b104c55a1ca28bc8.
- codebase/packages/bayesDP/src/ppexp.cpp, blob 0b9fb2f0a3f529baf9bfd0f7059c7fcff0dafe19.

New work: independent subject-level interval statistics, a closed-form reference for the package's fixed-alpha Gamma posterior, IID mean/SD Monte Carlo tolerances, an independent survival Laplace-transform check, consolidated evidence tables and a saved-evidence audit. Final numerical evidence was produced by installed CRAN bayesDP 1.3.8 without modifying its functions. Repository source is referenced to document the formula; installed-package Git identity is not asserted.
