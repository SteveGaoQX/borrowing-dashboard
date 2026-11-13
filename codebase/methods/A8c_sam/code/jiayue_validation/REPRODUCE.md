# Reproduction and audit

Use an R environment with SAMprior 3.0.0, RBesT 1.12.0, and jsonlite. From the repository root:

```bash
Rscript codebase/methods/A8c_sam/code/jiayue_validation/run_all.R --fresh
```

`--fresh` recomputes only this validation's cutoff caches in runs 4–7. The complete workflow recalibrates cutoffs, calculates analytic OC, simulates 64,000 fixed-seed trials, performs independent checks, and rebuilds the run records. Without `--fresh`, saved cutoff caches are reused. Old hashes do not certify newly generated files after a rerun.

Set `SAM_VALIDATION_LIB` if the dependencies are in another existing R library. Libraries are not bundled, downloaded, or installed automatically. Each completed `runs/<number>/run.R` reruns its task group and necessary summaries using the other archived inputs. Run 3 cannot execute without the real MDS-1 archive. Runs 1/2/8 share engine checks; runs 5/6/7 share the three continuous cases. See `run_all.R` for dispatch details.

Read-only audit:

```bash
python3 codebase/methods/A8c_sam/code/jiayue_validation/verify.py
```

The hash audit checks the saved delivery; it does not replace recomputation, model review, or Rockfish validation.

Reconstruction assumptions: cutoffs recalibrated to 5%; known sigma=3 for continuous outcomes; theta_h=121/302 for binary outcomes. Original SI cutoffs, historical records, and the author seed were unavailable. SAM comparisons pass the documented MCSE rule; auxiliary discrepancies remain, and survival OC is deferred.
