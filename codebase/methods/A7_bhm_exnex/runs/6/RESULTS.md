# A7 local results and interpretation

The requested binary and continuous fitting/checking steps have run. This does not mean every validation passed.

Binary Table I/III: 155/164 comparison records meet the recorded rule. Nine remaining records are in binary_paper_unresolved.csv. Examples include the nugget EXNEX tau median (approximately .387/.395 locally vs .36 in the paper), tau interval endpoints, and STRAT rounding. For unchanged stratum 8, independent STRAT median is 16.3773%, while the paper reports 17% for original data and 16% for nugget data. More local MCMC does not necessarily remove a deterministic rounding discrepancy; no hidden setting or paper-chain provenance is asserted.

All 40 paper EX-probability checks meet the absolute .02 criterion. The 60 binary cross-implementation posterior mean/EX-probability comparisons and eight degenerate-limit checks pass their MCSE rules. The exnexstan generated quantity uses reversed mixture weights: at p=.2 the odds inflation is16, whereas at .5 the defect disappears. Per-draw identity error is at most1.7e-14. Corrected current-stratum EX probability is about .230 versus the reported .499. Corrected quantities/native Onco comparisons pass8/8, but original Stan fits retain17/4 divergences. This is a defect confirmation with a disclosed sampling limitation.

Continuous: 64/64 matched-reference mean/SD checks pass. The models differ in known/unknown variance and priors; this is not three-way equality or a continuous EXNEX implementation. Exact mapping and interface workarounds are in ../4/MODEL_MAPPING.md.

Survival: existing SURV_EXNEX platform validation is retained as prior repository evidence. This submission did not rerun those fits. OC is deferred. Family-B/register decisions, normal EXNEX development and full Rockfish/repository validation remain outside the completed local scope.

The recommended overall state is partially validated, with unresolved paper cells and sampler warnings visible. Raw selected chains are in the separate full local evidence archive; the GitHub-sized package contains scripts, fixed inputs, model text, summaries, diagnostics and per-comparison tables. Default run.R audits saved records; --refit regenerates fits into an ignored workspace.
