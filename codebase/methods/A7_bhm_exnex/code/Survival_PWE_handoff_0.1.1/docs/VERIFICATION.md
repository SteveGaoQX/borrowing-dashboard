# Verification record (development snapshot)

- Built and installed survborrowpaper 0.1.1 from source.
- R CMD check --no-manual --no-build-vignettes --no-vignettes: Status OK,
  including tests/basic.R. Online package-index queries were unavailable in the
  sandbox; dependency checks used installed packages. No CRAN submission made.
- Checked hand-calculated interval exposure/events, event recoding, invalid
  records, repeated ids, explicit arm selection, delayed entry, K=7, and
  equivalent aggregate inputs.
- Original JAGS model strings match the preserved original core. Seeded MAP
  theta draws match the original implementation on a small regression example.
- RMAP EX probability endpoint tests at 0 and 1 pass.
- Historical prediction unchanged after altering target event counts, at fixed
  seed and other inputs (target data excluded from historical fitting).
- Public summary/draw checks: probability bounds, S(0)=1, nonincreasing draws.
- Three example methods completed with the supplied long MCMC controls; target
  screens and the RMAP historical screen passed in this run.
- Dataset/envelope/result files validate against the supplied standalone schemas.
- CLI invocation tested: success exit 0; unsupported method exit 3 with a
  schema-valid failed result. Short MCMC used for interface tests only.
- Standalone survival_general.R loads and runs the same public API without
  installing the package (dependencies still required).

These checks do not constitute complete statistical validation. In particular,
unchanged source is not proof of full paper fidelity; Combined reporting and
STRAT initial hierarchy need review. No universal robustness, treatment model,
ELIR ENE, Box predictive-tail implementation, full-pool anchor or actual
binary-dashboard integration is claimed.

Teacher repository was read-only reference. No remote writes, commits, branch
creation or pull requests were performed. Author/maintainer metadata and a
public redistribution license must be confirmed before publication.
