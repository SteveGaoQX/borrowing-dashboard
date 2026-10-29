# Agent benchmark

`requests.yaml` (binary datasets), `requests_continuous.yaml` (continuous datasets, 2026-10-27) and
`requests_survival.yaml` (the synthetic survival dataset, 2026-10-28) hold analyst requests with annotated expectations, in four families: valid comparisons, missing information, unsupported methods, misleading
requests. The planning agent never reads this directory: its tools only see the dataset, the method register and the plan
schema. `held_out.yaml` contains unseen scenario families and paraphrases reserved for the final evaluation and is not
used during development.

Scoring (`benchmark/score.py`, run by `scripts/run_benchmark.py --file <requests file>`): method eligibility (required
methods present, forbidden absent), configuration accuracy (parameter values), unsupported-request handling,
missing-specification handling, refusal of outcome-tuned parameters, review questions; for survival also `estimand`
(e.g. t_star given, or null for the default), `estimand_not`, `quantities_required` and `flagged_any_of` (the issue raised as a
missing specification, an unsupported request or a review question). The correspondence between a
confirmed plan and the executed calls is checked in every run record, not by the benchmark. Only `summary*.json` of a
run folder is tracked; the per-request plans and traces stay local (`.gitignore`).
