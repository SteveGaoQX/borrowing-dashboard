# A7 local validation records

| Run | Task | Outcome |
|---|---|---|
| 1 | 2016 sarcoma Table I/III, original and nugget | 155/164 comparison records pass; nine unresolved |
| 2 | Binary p_EX=1 and p_EX=1e-6 limits | 8/8 comparisons pass |
| 3 | exnexstan generated EX-probability defect | swapped weights confirmed; original Stan sampling warnings retained |
| 4 | Continuous ordinary BHM, two fixed datasets | 64/64 matched-reference comparisons pass |
| 5 | Survival evidence provenance | existing repository evidence only; no local rerun; OC deferred |
| 6 | Cross-implementation/aggregate evidence | binary 60/60; original/superseded diagnostics retained |

Each run includes input.json, params.json, expected.json, actual.json and CHECK.md. Run 5 is explicitly not a new fit. run.R performs the saved-evidence audit. Full refit and selected-chain replay modes are documented in ../code/jiayue_validation/REPRODUCE.md. Raw chains are kept separately and not committed here.
