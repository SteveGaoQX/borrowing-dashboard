# PSCL: propensity-score-integrated composite likelihood (binary, continuous)

Register entry `PSCL` 1.2. Method: Wang et al. (2020) and Chen et al. (2020). Code: `engines/R/16_engine_pscl.R`, which
wraps the authors' package psrwe. This note records engine behaviour that the code alone does not explain.

## Edge data: zero within-stratum SE

- Binary: a stratum whose rate is 0 or 1 has a binomial Wald SE of 0. Continuous: a stratum whose outcomes are all equal
  has a sample-SD SE of 0. The engine still analyses the data and warns; it does not refuse.
- Control side: flagged per stratum where nothing is borrowed and the control SE is 0 (where external controls are
  borrowed, the composite likelihood brings in their variance).
- Treatment side: flagged per stratum where the treatment SE is 0 (the treatment arm never borrows). The effect SE in that
  stratum then reflects the control side only; with both current arms at 0 and no borrowing, the effect SE is 0.
- Test: `engines/tests/testthat/test-pscl.R`, "a treatment arm with no (or only) responders ...".
