# A8c reproducible validation runs

Runs 1–9 are described in the method README. Each completed run contains `input.json`, `params.json` (including the seed), `expected.json`, `actual.json`, `CHECK.md`, and `run.R`. Run 3 explicitly records **NOT_RUN** because its reference inputs are unavailable; its record files are not passing results.

Recompute all completed tasks from the repository root:

```bash
Rscript codebase/methods/A8c_sam/code/jiayue_validation/run_all.R --fresh
```

The binary formula/posterior checks and Table 1 Case 1 are archived. The Table 2 SAM-column reconstruction is complete under the documented assumptions. MDS-1 still requires the external archive. Survival Table S4 and other survival OC remain deferred under Steve's latest instruction. Auxiliary comparator discrepancies are retained in run 9.
