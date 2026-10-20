# codebase/ — one folder per borrowing method, with the code that runs it

Started 2026-10-19 after the group meeting. Prof. Xu's instruction: do not just keep a table of methods; for every method
make a folder, put the actual code in it, and confirm that the code exists and runs. Yao Zhao's task checklist
(`Dynamic_Borrowing_Task_Checklist.xlsx`, 2026-10) gives the order of work; this folder is where tasks 1–4 of that list
live. Tasks 5–6 (MCP tools / skills, agentic flow) build on it from `src/dynborrow/`.

| Yao Zhao's task | Where it lives here | Status column in CHECKLIST.csv |
|---|---|---|
| 1. Organize code for each method (official codebase or validated local implementation; record source and version) | `packages/<pkg>/` (snapshots) + `methods/<row>/README.md` + `smoke_test.R` | `codebase_links`, `local_status`, `confirm_status` |
| 2. Method metadata (description, use cases, edge cases) | `methods/<row>/METADATA.md` | `metadata_status` |
| 3. Hyperparameter guide (each hyperparameter, how to choose it, example settings) | `methods/<row>/HYPERPARAMS.md` | `hyperparams_status` |
| 4. 3–5 validated reproducible runs (saved inputs, fixed seeds and hyperparameters, checked against a trusted reference) | `methods/<row>/runs/<k>/` | `simulation_validation_status` |
| 5. MCP tools and skills per method; agent calls reproduce task-4 runs | `src/dynborrow/agent/`, `engines/` adapters | — |
| 6. Agentic flow: skills index → query → tool → result | `src/dynborrow/agent/orchestrator.py` | — |

## Layout

```
codebase/
  README.md                this file
  CHECKLIST.csv / .xlsx    the shared table: one row per method, the status columns below (assembled from methods/*/status.json)
  packages/
    INDEX.csv              every snapshot: upstream, commit, version, renv.lock version, review rows that use it
    <pkg>/                 snapshot of the upstream repository (no .git; pkgdown sites and files > 1.5 MB left out; SOURCE.md says what)
  methods/
    <row>_<slug>/          one folder per review row kept in version one (row ids A1 … B10 as in borrowing_methods_table.md)
      README.md            candidate code (up to three, most popular first), the one we use and why, how to run it, what is missing
      status.json          machine-readable status (schema below); CHECKLIST.csv is built from these
      smoke_test.R         loads the chosen code and runs one tiny example; writes smoke_result.json
      smoke_result.json    output of the last smoke test (where, when, package version, numbers)
      METADATA.md          task 2 (DRAFT until reviewed)
      HYPERPARAMS.md       task 3 (DRAFT until reviewed)
      runs/                task 4: one subfolder per validated run (input.json, params.json, seed, expected.json, actual.json, CHECK.md)
  parked/
    <row>_<slug>/README.md methods dropped from version one (A3d, A12, A13, A16, B7, B11, B12) and where their code is
  .library/                R library for smoke tests on this Mac (git-ignored); engines/renv/library is read-only for this folder
```

`packages/` is produced by `python3 scripts/vendor_packages.py` from the shallow clones in
`stat_ai/borrowing_review/src/` (made by `borrowing_review/fetch_sources.sh`). Snapshots are never edited by hand.

## Status vocabulary (Yao Zhao's four columns, plus two for tasks 2–3)

| Column | Values | Meaning |
|---|---|---|
| `codebase_links` | up to three `name (kind, version): url` | the most popular code for the method, official first: CRAN package, GitHub package, authors' scripts, journal supplement, in-house implementation |
| `local_status` | `saved` / `not saved` | the chosen code (and the other candidates when they are small) is in `codebase/packages/` with SOURCE.md, is an in-house file in `engines/`, or is a copy in `methods/<row>/code/` with a SOURCE note (authors' supplement code, in-house scripts) |
| `confirm_status` | `codebase confirmed` / `not checked` / `needs rockfish` | `smoke_test.R` ran the chosen code on a tiny example on this Mac (`codebase confirmed`), or it cannot run here (needs CmdStan / compilation / JAGS) and must be confirmed on Rockfish |
| `simulation_validation_status` | `validated` / `partially validated` / `not validated` | `validated` = every endpoint in the row's scope has a documented check against an independent implementation or a trusted published reference with a stated tolerance; `partially validated` = such a check exists for the binary endpoint only (today: the engines/ test-suite); `not validated` = smoke-level agreement or paper examples inside a smoke test only. Round 2 moves every check into `runs/<k>/` |
| `metadata_status`, `hyperparams_status` | `draft` / `reviewed` / `missing` | task 2 and 3 documents |

Rules that apply on this Mac: no R package compilation (the Mac toolchain cannot build Stan or Rcpp sources; see
`docs/ADR-002-remote-execution-rockfish.md`). Smoke tests may install CRAN **binaries** (`type = "binary"`) or pure-R
source packages into `codebase/.library`; anything with a `src/` directory that is not already in `engines/renv/library`
is `needs rockfish`. The same `smoke_test.R` runs unchanged on Rockfish through `rockfish/env.sh`.

## status.json

```json
{
  "row_id": "A5", "slug": "rmap", "method_id": "RMAP", "name": "MAP / robust MAP",
  "endpoints_in_scope": ["binary", "continuous", "survival"],
  "codebase_links": [
    {"name": "RBesT", "kind": "cran", "version": "1.11-0", "url": "https://github.com/Novartis/RBesT", "endpoints": ["binary", "continuous", "count"], "note": "reference implementation"}
  ],
  "chosen": "RBesT", "chosen_reason": "…",
  "local_status": "saved", "local_path": "codebase/packages/RBesT",
  "confirm_status": "codebase confirmed",
  "confirm_evidence": {"where": "mac", "date": "2026-10-19", "command": "Rscript codebase/methods/A5_rmap/smoke_test.R", "package_version": "1.12-0", "summary": "…"},
  "simulation_validation_status": "partially validated",
  "validation_evidence": "engines/tests/testthat/test-reference-runs.R reproduces the RBesT vignette (binary)",
  "metadata_status": "draft", "hyperparams_status": "draft",
  "endpoint_gaps": {"survival": "no package has a censored-likelihood rMAP; port Roychoudhury 2020 WinBUGS"},
  "todos": ["…"],
  "updated": "2026-10-19", "updated_by": "round-1 agent"
}
```

`method_id` is the identifier in `src/dynborrow/register/methods.yaml` when the method is registered there, else `null`.

## Where the evidence comes from

- `stat_ai/borrowing_review/borrowing_methods_table.md` — the verified method × endpoint × paper/code table (row ids).
- `stat_ai/borrowing_review/platform_todo_draft.md` and `platform_todo_detail.md` — what is missing per row and the task split.
- `stat_ai/borrowing_review/sources.md` — canonical URL, version and model-defining files for every package.
- `src/dynborrow/register/methods.yaml` and `engines/tests/testthat/` — what the platform already runs and how it was validated.
