# Compare-all mode: covariate screening and every available method on one dataset

2026-11-17 · Sijia Zhu · extends the LangGraph workflow (`src/dynborrow/agent/workflow.py`, merged in b74bfcb)

## What it does

An analyst loads a dataset and asks the system three questions:

1. Do the external controls need covariate adjustment?
2. Which methods can run on this dataset, and why not the others?
3. What does each available method give?

Compare-all mode answers all three in one LangGraph run:

```mermaid
flowchart LR
    S[screen<br/>deterministic] --> L[load_plan<br/>same gates as every plan] --> R{{review<br/>interrupt: analyst}}
    R -->|screen_options| S
    R -->|approve + plan hash| E[execute<br/>run_plan, R engines] --> C[compare<br/>deterministic table] --> X[explain<br/>explanation agent]
    R -->|reject| END((end))
    C -->|no model| END
```

| Node | Owner | Output |
|---|---|---|
| `screen` | `dynborrow.screening` (no LLM) | covariate assessment, every register method's availability with reasons, a draft plan with every available method |
| `load_plan` → `review` | existing workflow | the plan passes `PlanningToolbox.validate_plan`, then waits for the analyst; the review payload carries the screening |
| `execute` | existing `run_plan` | engine results; a failed configuration does not stop the others |
| `compare` | `screening.comparison_table` (no LLM) | one row per configuration, numbers copied from the engine results |
| `explain` | existing explanation agent | text whose numbers are filled in and checked by the program; its context carries the covariate verdict |

Start the graph with `comparison_start(screen_options)`. At review the analyst can approve (name and plan hash), reject,
or answer `{"screen_options": {...}}` to change the clinical margin, parameters (`overrides`) or the method set
(`exclude`). The screen then runs again and the plan needs a new confirmation. With `adapter=None` the run ends at the
table.

## The covariate verdict (`assess_covariates`)

The assessment compares the current trial (both arms) with the external controls on every recorded covariate.

- **Balance**: the standardized mean difference (SMD) per covariate. Below 0.1 counts as negligible (Austin 2009; Stuart
  2010). At 0.25 or above, regression alone cannot be trusted to remove the imbalance (Rubin 2001). The verdict follows
  the largest absolute SMD: `negligible`, `moderate` or `substantial`.
- **Overlap**: a main-effects logistic propensity model of trial membership. The overlap is flagged when its c-statistic
  is 0.8 or above, or when more than 10% of the external controls fall outside the current trial's propensity range.
- **Without participant-level records**: the verdict is `no_covariates`, and PSCL and PS_SAM are excluded with the
  register's reason.

The verdict sets the note on each method:
- covariate-aware methods: optional, recommended or priority;
- aggregate-data methods under a substantial imbalance: "may be biased".

The verdict never removes a method. Balance on recorded covariates cannot show an outcome drift the covariates do not
explain; the engines' conflict diagnostics cover that.

The same assessment is a new read-only planning tool, `assess_covariates` (prompt planning-v0.10). The planning agent
can therefore use it in the ordinary workflow too.

## The plan (`comparison_plan`)

- It starts from `plans.example_plan`: anchors, PP_FIXED, NPP, RMAP, SAM, and with covariates PSCL and PS_SAM.
- Every other compatible ready method is then added with its register defaults: DISCOUNT_PRIOR, TEST_THEN_POOL,
  COMMENSURATE, and survival NPP.
- Four parameters have no register default: the fixed a0, the SAM and PS_SAM margins, and PSCL's `total_borrow`. They take
  the example plan's documented values and are listed in `review_questions`, so the analyst sees them before confirming.
- A configuration the gates refuse is dropped with the gates' reason. The anchors are never dropped. One example:
  survival NPP has no log HR yet, while the survival estimand reports one.
- An override that changes a parameter also rewrites that configuration's label and id from the values that will run
  (PP_FIXED with a0 0.3 becomes `pp_fixed`, "Power prior with fixed discount a0 (a0 = 0.3; set by the analyst)"), because the example
  plan's names spell out its own values (`pp_a0_0.5`, "Power prior a0 = 0.5").

## The table (`comparison_table`)

- One row per configuration, in plan order. Numbers are copied from results with status `ok` only: a result the runner
  rejected at schema validation keeps its fields, and none of them reaches the table.
- Each row carries the decision rule as it was evaluated (quantity, direction, threshold). The report's probability
  column is headed from it, so a lower-is-better endpoint reads `P(mean_difference < 0)`.

## Example (synthetic_pscl_imbalanced_v1, binary)

The external controls are shifted 0.5 SD on x1 and x2. The outcome model is shared, and the truth is p_control = 0.391.

- The verdict is `substantial` (largest |SMD| 0.52, on x2).
- Ten methods ran in about 20 s (4 workers) (COMMENSURATE, which uses Stan, was left out).
- The current and external controls have the same raw rate, 0.44, so every aggregate-data method returns 0.440–0.442.
- The two covariate-aware methods move towards the truth: PSCL 0.420, PS_SAM 0.427.

`tests/test_comparison_workflow.py::test_live_engines_on_the_imbalanced_example` checks this.

Run it with `python scripts/demo_compare_all.py` (add `--provider claude_code` for the explanation agent). The script
writes `runs/compare_all/<run>/report.md`.

## Tests

- `tests/test_screening.py`, 20 tests:
  - SMD and c-statistic by hand;
  - every example dataset's verdict, with a large balanced sample for `negligible`;
  - the chance imbalance in the "balanced" example (its realised x3 prevalence is 0.25 against 0.48);
  - the planning tool;
  - the plan has every available method and passes the gates;
  - overrides, exclusions, and invalid overrides;
  - the table copies engine numbers;
  - failed rows;
  - review fixes of 2026-11-18: labels after an override, rejected results, the decision rule in the table.
- `tests/test_comparison_workflow.py`, 8 tests:
  - no model call before review;
  - the complete chain;
  - rescreen needs a new hash;
  - partial failure;
  - no model;
  - a text correction without a model is refused;
  - rejection;
  - the live engine run.
