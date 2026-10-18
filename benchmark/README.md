# Agent benchmark

`requests.yaml` holds analyst requests with annotated expectations, in four families: valid comparisons, missing
information, unsupported methods, misleading requests. The planning agent never reads this directory: its tools only
see the dataset, the method register and the plan schema. `held_out.yaml` contains unseen scenario families and
paraphrases reserved for the final evaluation and is not used during development.

Scoring (see `scripts/score_benchmark.py`): method eligibility (required methods present, forbidden absent),
configuration accuracy (parameter values), unsupported-request handling, missing-specification handling,
correspondence between the submitted plan and the executed calls (checked by the runner's record).
