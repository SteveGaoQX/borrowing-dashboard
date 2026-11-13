# Reproduction modes

## Saved-evidence audit (default)

From the repository root:

```bash
Rscript codebase/methods/A7_bhm_exnex/code/jiayue_validation/run_all.R
```

This calls the Python file/hash and comparison-table audit; it does not refit MCMC or claim an independent recomputation from summaries. Every numbered run's `run.R` uses this saved-evidence audit. It requires Python3 and base R, without the Bayesian packages.

## Refit from source

```bash
Rscript codebase/methods/A7_bhm_exnex/code/jiayue_validation/run_all.R --refit
```

Install RBesT, OncoBayes2, bhmbasket, hdbayes, historicalborrow, cmdstanr, rjags, posterior and jsonlite in advance; also JAGS and CmdStan. Versions are saved in runs/6/sessionInfo.txt. Set T3_CMDSTAN to an installed CmdStan path, or configure cmdstanr. Set A7_VALIDATION_LIB to existing R library paths separated by the platform path separator when needed. No package/library installation is performed by this workflow.

A new refit may take substantially longer than a saved audit. It samples all paper, limit, defect and continuous fits and writes the internal fit tree into runs/_replay (ignored by Git), or A7_VALIDATION_WORKDIR if supplied. Refit refuses an existing chain cache; use a new work directory rather than silently changing settings under old chains. Reference source is copied into this workspace so Stan compilation does not modify archived snapshots. No new survival fit or OC is run.

The refit pipeline runs the original fitting scripts, native historicalborrow workaround, original exnexstan model, native Onco probability reference, marginal Onco probability reconstruction, diagnostics and independent comparisons. Priors, seed and numerical methods match the archived protocol. New chains need review; exact posterior chains or the same pass count cannot be guaranteed across platforms. Remaining centered-model divergences must not be hidden.

## Replay the separately saved selected chains

Extract the original full selected-draw evidence archive and set A7_VALIDATION_WORKDIR to its root (containing runs/, reference/ and results/). Then run the entry point with --replay. This recomputes comparisons from saved target chains without refitting. The original full local evidence archive is separate from this GitHub-sized submission.

The GitHub submission intentionally omits RDS chains, duplicate raw objects, raw Stan CSV, compiler outputs and installed libraries. It retains fixed observed inputs, generated model text, summaries, diagnostics and per-comparison numeric records. Small evidence files are under numbered runs; the internal work-tree names used during replay are documented in the scripts. Reviewed runs/1–6 are not overwritten automatically by refit/replay; compare the new results with the archived results before updating them.
