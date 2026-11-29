# B2 runs/6: psrwe's other standard-error methods (sjk, cjk, sbs, cbs)

Status (2026-11-27, Sijia): **passed.** All four methods equal an independent computation (largest difference 5.1e-15), on a binary
and a continuous dataset. Conclusion for each, below: sjk, cjk and sbs are correct and could be offered; cbs is
correct as psrwe defines it but fragile, and should not be offered as it is.

## What is checked

The platform's PSCL engine offers only `stderr_method = "jk"` (jackknife inside each stratum, runs/1 and 5). psrwe 3.2-2
has four more (`psrwe_compl`):

- **sjk**, simple jackknife: every participant in a stratum left out once; strata, borrowed amounts N_borrow,s and the
  overall weights (stratum counts) stay at their full-data values.
- **cjk**, complex jackknife: every participant (trimmed ones included) left out once and the whole chain refitted:
  PS, strata, trimming, overlaps, allocation, estimate.
- **sbs**, simple bootstrap: resampling within each source × arm × stratum cell, strata and N_borrow,s fixed.
- **cbs**, complex bootstrap: the same resampling, then the whole chain refitted.

The jackknife SEs are √((n − 1)/n · Σ (θ₋ᵢ − θ)²) and the bootstrap SEs √(mean_b (θ_b − θ)²), both around the
full-data estimate; failed refits are dropped. References, with no psrwe code: our own closed-form estimator with fixed
strata (sjk, sbs); leave-one-out and bootstrap refits of `pscl_reference()` (cjk, cbs), with the overlaps of each psrwe
refit plugged in (overlap is checked separately in runs/1), and also with the reference's own overlap integration. For
the bootstraps, psrwe's resampling is replayed on the same random stream (psrwe_est and psrwe_borrow draw no random
numbers), so each resample can be compared exactly. Data: `synthetic_pscl_imbalanced_v1` (binary) and
`synthetic_pscl_continuous_imbalanced_v1`, 5 strata, distance allocation, A = 40.

## Result (actual.json): overall SE of control / treatment / effect

| data | jk (exposed) | sjk | cjk | sbs (B 4000) | cbs (B 1000) |
|---|---|---|---|---|---|
| binary | 0.0436 / 0.0484 / 0.0670 | 0.0440 / 0.0510 / 0.0694 | 0.0560 / 0.0502 / 0.0972 | 0.0415 / 0.0482 / 0.0652 | 0.0452 / NA / NA |
| continuous | 0.597 / 0.757 / 0.974 | 0.604 / 0.775 / 0.994 | 0.624 / 0.768 / 1.092 | 0.571 / 0.742 / 0.957 | 0.621 / NA / NA |

| method | largest difference to the reference | other |
|---|---|---|
| sjk | 2.4e-15 | — |
| cjk | 5.1e-15 | 0 failed refits; with the reference's own overlaps the SEs differ by ≤ 3.5e-5 (relative) |
| sbs | 4.4e-16 | smallest resampling cell 10 |
| cbs | 2.2e-16 (control) | 2 of 1,000 refits failed and were dropped; in 1 of 1,000 resamples a refitted stratum had no treated patient, so the treatment and effect SEs are undefined in psrwe and in the reference alike |

## Conclusion, one per method

- **sjk: correct.** Close to jk (it also leaves out treated patients); could be offered. Adds little over jk.
- **cjk: correct**, and the only one that carries the uncertainty of estimating the PS and the strata: the effect SE is
  45 % (binary) and 12 % (continuous) larger than jk's. examples/oc_demo_pscl/FINDINGS.md found jk slightly
  anti-conservative partly for that reason, so cjk is the candidate to offer, as an option (it refits the chain n
  times: about 8 s for 450 participants here).
- **sbs: correct.** Random: reproducible only with the engine's seed (the engine sets it). Close to jk; could be
  offered, adds little.
- **cbs: correct as psrwe defines it, but not to be offered as it is.** One resample with a refitted stratum that has
  no treated patient turns the treatment and effect SEs into NA (here 1 in 1,000, in both datasets), and failed refits
  are dropped silently.

Offering sjk, cjk or sbs is a change of the PSCL entry in `src/dynborrow/register/methods.yaml` (the platform) and is
not made here.

## Rerun

```
cd codebase/methods/B2_pscl/runs/6 && Rscript run.R      # about 5 minutes
```
Run in Claude's cloud workspace, R 4.3.3, psrwe 3.2.2.
