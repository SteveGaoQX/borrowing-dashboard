# A11 — Bayesian discount prior (Haddad et al. 2017; bayesDP)

Review row A11, register id `DISCOUNT_PRIOR`. A power prior on the (pooled) historical controls whose exponent α is set by
the data: a "stochastic comparison" of the current and historical control parameters under their independent posteriors
gives p̂ = 2·min{P(θ_c < θ_h), P(θ_c > θ_h)}, and a prespecified **discount function** maps p̂ to α = α_max·F(p̂)
(Weibull cdf with shape 3 and scale 0.135, a scaled Weibull, or the identity). The control posterior is then a conjugate
update with the historical data down-weighted by α; the treatment arm is analysed without borrowing (or with its own
discount when historical treatment data exist).

## Candidate code

| # | name | kind | version | URL | endpoints | snapshot |
|---|---|---|---|---|---|---|
| 1 | **bayesDP** (`bdpbinomial`, `bdpnormal`, `bdpsurvival`, `bdplogit`, `bdplm`, `alpha_discount`, `probability_discount`) | cran (GitHub source by the maintainer; Haddad is a co-author) | 1.3.8 (loaded 1.3.8) | https://github.com/graemeleehickey/bayesDP · https://cran.r-project.org/package=bayesDP | binary, continuous, survival (piecewise exponential), logistic / linear regression | `codebase/packages/bayesDP` (commit 1d34726, 2026-06-25) |
| 2 | `engine_discount_prior` (exact p̂ by quadrature, conjugate Beta posterior; bayesDP `method = "fixed"` semantics) and `engine_discount_prior_bayesdp` (cross-check engine) | in-house | borrowengines 0.1.0 | `engines/R/20_engine_discount_prior.R` (this repository) | binary | in-house file in `engines/` |
| 3 | `engine_discount_prior_survival` (calls bayesDP 1.3.9's own survival functions, as `bdpsurvival(method = "fixed")`, on interval summaries, control only) | wrapper | borrowengines 0.1.0 | `engines/R/40_engine_discount_survival.R` (this repository) | survival | in-house file in `engines/` |

No authors' scripts or journal-supplement code were found: the source paper (Haddad et al. 2017, *J Biopharm Stat*) is
paywalled and has not been read (review table §6 item 4); bayesDP is the implementation its DESCRIPTION cites.

**We use bayesDP 1.3.9** (CRAN binary; installed with its new dependency detectseparation and that package's ROI, ROI.plugin.lpsolve, lpSolveAPI, registry, slam). It is the reference implementation (co-authored by the method's first author), on CRAN, with
its own conjugate-pinned tests; it is in the engines renv library as a binary (it has compiled code in `src/`, so it must
not be source-installed on this Mac). The in-house analytic engine is the platform's primary engine and is cross-checked
against it.

## Smoke test

```
cd /Users/stevegao/Documents/Codex/AI_agent_26fall/borrowing-dashboard
Rscript codebase/methods/A11_discount_prior/smoke_test.R      # ~1 s; writes smoke_result.json
```

Historical controls 20/80, current control 13/30, treatment 18/30; `bdpbinomial(method = "fixed",
discount_function = "weibull", weibull_shape = 3, weibull_scale = 0.135, a0 = b0 = 1, number_mcmc = 20000)`, seed 20261019.
Result on this Mac (2026-10-19): p̂ = 0.0646 (exact 0.0637), α = 0.104 (exact 0.0995), posterior mean of p_c = 0.3993
(exact 0.4001), P(p_t > p_c) = 0.953. All within the engine-test tolerances (p̂ 0.01, α 0.02, mean 0.005). Status **ok**.

Additionally, the bayesDP snapshot's own test-suite (`codebase/packages/bayesDP/tests/testthat`, 8 files, 122
expectations, including conjugate-pinned posteriors) was run against the installed 1.3.8 from a scratch copy on
2026-10-19: 0 failures.

## Versions

Loaded bayesDP 1.3.9 = engines renv.lock; the source snapshot in `codebase/packages/bayesDP` and the 2026-10-19 checks above are 1.3.8 (1.3.9 changed the survival code and added input checks; the binary and continuous engine tests pass unchanged under 1.3.9). Binary built under R 4.5.2, loads in 4.5.1
with a warning. Note the package default `discount_function = "identity"` and `method = "mc"`, whereas the platform
register defaults to `"weibull"` and uses `method = "fixed"`; always pass both explicitly.

## Validation evidence (binary and continuous; fixed-alpha survival check added)

- `engines/tests/testthat/test-discount-prior.R` (65 expectations; re-run 2026-10-19, all pass): bayesDP `method = "fixed"`
  vs the analytic engine (p̂ within 0.01, α within 0.02, posterior mean/sd within 0.005); `fix_alpha` equals the fixed
  power prior PP_FIXED to 1e-10; α_max = 0 equals no borrowing; exact p̂ equals Monte Carlo p̂ within 0.005.
- bayesDP's own tests (above) pin one-arm binomial and normal posteriors to conjugate closed forms.
- Continuous (2026-10-27): the platform engine `engine_discount_prior_normal` (`engines/R/23_engines_continuous_stage3.R`,
  arm sds known) equals its closed form to 1e-12 and PP_FIXED / NO_BORROW at its limits; against `bdpnormal(method = "fixed")`
  it agrees within Monte Carlo error once bdpnormal's variances are pinned (n x 10^4, sd x 100), and on the raw data the
  only difference is bdpnormal's t-type posteriors (unknown variance), reproduced exactly by numerical integration
  (`engines/tests/testthat/test-continuous-discount-prior.R`; numbers in `status.json` and docs/design/CONTINUOUS_ENDPOINT.md).

## Endpoint gaps

- **Continuous:** none since 2026-10-27 (platform engine with the known-sd convention, cross-checked against `bdpnormal`).
- **Survival:** platform engine since 2026-12-20 (DISCOUNT_PRIOR 1.2, `engine_discount_prior_survival`, engines/R/40_engine_discount_survival.R): bayesDP 1.3.9 `bdpsurvival(method = "fixed")` on the dataset's intervals, control arm only, historical studies pooled; the engine calls bayesDP 1.3.9's internal `posterior_survival()` and `bdp_survival_effect()` on one row per interval and refuses any other version (1.3.8 has the survival errors fixed in 1.3.9); test-discount-survival.R checks every draw against the public `bdpsurvival()` on patient-level data. Earlier, the requested fixed-alpha PWE numerical check is complete using installed bayesDP 1.3.8. See [survival validation](code/jiayue_survival_validation/README.md) for the explicit Gamma reference, results, environment and rerun commands. No paper-table reproduction is claimed.
- **Count:** absent from the package; paper side unread (paywalled).

## TODOs

1. Save runs under `runs/` (see `runs/README.md`).
2. **Completed — survival:** fixed-alpha `bdpsurvival` versus the explicit package-model Gamma closed form, with all six interval mean/SD checks within three MCSE. See [evidence and rerun instructions](code/jiayue_survival_validation/README.md).
3. Count: read Haddad et al. 2017 (library access) before deciding whether a count version is defined.
4. Continuous: no unknown-variance (bdpnormal-type) version; the platform keeps the known-sd convention (Steve, 2026-10-27).
5. `method = "mc"` (one α per draw) is a different estimator from `"fixed"`; decide whether the platform should ever offer it.

