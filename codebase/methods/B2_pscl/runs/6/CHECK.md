# B2 runs/6: psrwe's other standard-error methods (sjk, cjk, sbs, cbs)

Result: passed. All four equal an independent computation (largest difference 5.1e-15) on a binary and a continuous
dataset. sjk, cjk and sbs could be offered; cbs should not be offered as it is.

The engine offers only `jk` (jackknife within strata, runs/1 and 5). psrwe 3.2-2 also has:
- sjk: leave each participant out, strata and borrowed amounts fixed;
- cjk: leave each participant out and refit everything (PS, strata, trimming, overlaps, estimate);
- sbs: bootstrap within source × arm × stratum, strata fixed;
- cbs: the same bootstrap, refitting everything.

References with no psrwe code: our closed-form estimator with fixed strata (sjk, sbs), and refits of
`pscl_reference()` (cjk, cbs). psrwe's resampling is replayed on the same random stream, so each bootstrap resample is
compared exactly. Data: `synthetic_pscl_imbalanced_v1` and `synthetic_pscl_continuous_imbalanced_v1`, 5 strata,
distance, A = 40.

Overall SE of control / treatment / effect:

| data | jk | sjk | cjk | sbs (B 4000) | cbs (B 1000) |
|---|---|---|---|---|---|
| binary | 0.0436 / 0.0484 / 0.0670 | 0.0440 / 0.0510 / 0.0694 | 0.0560 / 0.0502 / 0.0972 | 0.0415 / 0.0482 / 0.0652 | 0.0452 / NA / NA |
| continuous | 0.597 / 0.757 / 0.974 | 0.604 / 0.775 / 0.994 | 0.624 / 0.768 / 1.092 | 0.571 / 0.742 / 0.957 | 0.621 / NA / NA |

| method | largest difference | note |
|---|---|---|
| sjk | 2.4e-15 | close to jk, adds little |
| cjk | 5.1e-15 | the only one that includes the uncertainty of the PS and strata: effect SE 45 % (binary) and 12 % (continuous) larger than jk. Candidate to offer as an option (about 8 s for 450 participants) |
| sbs | 4.4e-16 | close to jk; reproducible only with the engine's seed |
| cbs | 2.2e-16 (control) | 2 of 1,000 refits fail and are dropped silently; in 1 of 1,000 a refitted stratum has no treated patient, so the treatment and effect SEs are NA |

Offering sjk, cjk or sbs would be a change to the PSCL entry in `methods.yaml`; not made here.

Rerun: `cd codebase/methods/B2_pscl/runs/6 && Rscript run.R` (about 5 minutes)
