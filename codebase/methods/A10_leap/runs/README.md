# A10 validation results

The maintainer requested one table row per fit/repetition rather than one folder per fit. Completed results now live in `../code/jiayue_validation/fits.csv`, with comparison rows in `comparisons.csv` and one input table in `input.csv`. See the method README for audit and rerun commands.

- Requested native binary smoke and near-boundary checks: complete, pending maintainer review.
- The separate extended run assesses convergence without changing the original short smoke result.
- Survival source search: executable sLEAP code not found in checked public sources; numerical comparison not run; further search deferred by user on 2026-11-16.
- Previously proposed broader recovery simulation, prior-sensitivity/identifiability demonstration and paper application reproduction are not claimed complete and are outside this submission’s requested checks.

No new per-fit run folders are submitted. Platform support-boundary registration remains the src maintainer’s responsibility.
