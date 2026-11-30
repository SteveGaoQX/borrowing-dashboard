# B6 runs

Each run folder has input.json, params.json, seed.txt, expected.json, actual.json and CHECK.md. actual.json `pass` and
`verdict` count every rule of expected.json; `rule_checks` lists each one with our value, the limit and how far it is
missed. runs/1, 2, 3 and 6 get them from `python3 verdict.py <k>`, runs/4 from `summarise.R`, runs/5 from `compare.py`.
runs/1–3 use one cohort (`cohort.R`, matched external controls in `1/matched_external_ids.json`). MDS-1 has no B6 method.

| # | run | reference and tolerance | result |
|---|---|---|---|
| 1 | psBayesborrow ↔ psborrow2, same data and model, three endpoints, two precision priors | each other; mean and SD within 2 MCSE | partly passed, 10/12: binary at Gamma(0.5, 0.125) z 2.05 / 2.36; within 2 MCSE on a repeat with new seeds (reported, not counted) |
| 2 | noborrow / fullborrow, flat priors | glm / lm / survreg MLE; 0.1 MLE-SE | passed, 6/6 (largest 0.055) |
| 3 | degenerate τ | τ → 0: fullborrow, 2 MC SE; τ → large: separate-intercept MLE, 0.1 MLE-SE | partly passed, 4/6: binary τ → large 0.106 MLE-SE; continuous τ → 0 3.72 MC SE; 13–17 % divergent draws at τ → 0 |
| 4 | OC against drift, 8 scenarios × 500 (Cannon) | between the fences, 2 MC SE; noborrow type I error 0.025 ± 0.014; no-drift fullborrow unbiased | partly passed, 38/40: noborrow type I error 0.042 and 0.044; half-normal(0.5) type I error 0.060 under adverse drift |
| 5 | psborrow2 PS-weighting vignette | the printed numbers, to the last digit | passed, 99/99 |
| 6 | psborrow2 PS-weighting route on the smoke-test data | weighted MLE, 0.1 MLE-SE; commensurate between the fences | passed, 8/8 |
