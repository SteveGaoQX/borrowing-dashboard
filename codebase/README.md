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
`stat_ai/borrowing_review/src/` (made by `borrowing_review/fetch_sources.sh`). Snapshots are never edited by hand. A
local change to a snapshot is kept as a patch in `scripts/vendor_patches/` and applied by the script on every copy, with a
record in the snapshot's SOURCE.md and SOURCE.json (one so far: SelectiveIntegrative 2.0.1).

## Status vocabulary (Yao Zhao's four columns, plus two for tasks 2–3)

| Column | Values | Meaning |
|---|---|---|
| `codebase_links` | up to three `name (kind, version): url` | the most popular code for the method, official first: CRAN package, GitHub package, authors' scripts, journal supplement, in-house implementation |
| `local_status` | `saved` / `not saved` | the chosen code (and the other candidates when they are small) is in `codebase/packages/` with SOURCE.md, is an in-house file in `engines/`, or is a copy in `methods/<row>/code/` with a SOURCE note (authors' supplement code, in-house scripts) |
| `confirm_status` | `codebase confirmed` / `not checked` / `needs CmdStan` | `codebase confirmed` = `smoke_test.R` ran the chosen code on a tiny example on a named machine (`confirm_where`: this Mac, Rockfish or a teammate's computer); `needs CmdStan` = the chosen code needs CmdStan or another compile step that this Mac does not have, so it has not run yet (it can be confirmed on Rockfish or any computer with CmdStan); `not checked` = not run yet |
| `simulation_validation_status` | `validated` / `partially validated` / `not validated` | `validated` = every endpoint that has code anywhere has a documented check: (a) the engines test-suite against a closed form, a second implementation or a published example; (b) the official package (the method authors' or the reference implementation) called in the standard way in one of our completed studies (WOW, T-RECS, multi_type); or (c) an in-house implementation checked against an independent implementation, the authors' code, a closed form or a published table, with the numbers recorded in the repository (smoke_result.json, MDS-1, own_projects/evidence). `partially validated` = true for some of those endpoints only; `not validated` = none (agreement between implementations without a reference, or runs without a check, do not count). Endpoints with no code anywhere are gaps, not validation failures. Round 2 turns every check into a re-runnable `runs/<k>/` folder (Yao's task 4) |
| `validation_by_endpoint` | per endpoint in scope: `validated` / `not validated` / `no code` + evidence | the same rule applied endpoint by endpoint, so a method validated for binary and continuous but with no survival code anywhere reads as such |
| `validation_summary_en` | per endpoint of `validation_by_endpoint`: one English sentence, at most 30 words | what was checked against what, and the result, for readers of the Borrowing Studio's method list (shown next to the status words) and the checklist column next to `validation_by_endpoint`; whoever changes an endpoint of `validation_by_endpoint` rewrites that endpoint's sentence in the same commit (`tests/test_build_checklist.py` checks that the endpoints match) |
| `own_project_use` | list of {project, file, commit, endpoints, scale, evidence, verdict} | where the method was already implemented and run in Steve's own research projects (WAIC_gated / WOW paper, RWD_survival / T-RECS, multi_type_data, on Rockfish `~/research_project/`): an implementation used in a completed simulation study with a documented check counts as validation evidence |
| `metadata_status`, `hyperparams_status` | `draft` / `reviewed` / `missing` | task 2 and 3 documents |

Rules that apply on this Mac (Steve's MacBook, not on other computers): no R package compilation (its toolchain cannot
build Stan or Rcpp sources, `docs/HANDOFF.md` item 8, and `docs/ADR-002-remote-execution-rockfish.md` keeps CmdStan off
the laptop). Smoke tests may install CRAN **binaries** (`type = "binary"`) or pure-R
source packages into `codebase/.library`; anything with a `src/` directory that is not already in `engines/renv/library`
needs compilation and cannot be confirmed here. The same `smoke_test.R` runs unchanged on Rockfish through
`rockfish/env.sh`, or on any computer with a working toolchain and CmdStan (record that machine in `confirm_where`).

## status.json

```json
{
  "row_id": "A5", "slug": "rmap", "method_id": "RMAP", "name": "MAP / robust MAP",
  "endpoints_in_scope": ["binary", "continuous", "survival"],
  "claims": [{"who": "名字", "github": "GitHub 账号", "endpoints": ["survival"], "task": "…", "state": "进行中", "recorded": "2026-11-10", "where": "分支 名字/A5-简述"}],
  "codebase_links": [
    {"name": "RBesT", "kind": "cran", "version": "1.11-0", "url": "https://github.com/Novartis/RBesT", "endpoints": ["binary", "continuous", "count"], "note": "reference implementation"}
  ],
  "chosen": "RBesT", "chosen_reason": "…",
  "local_status": "saved", "local_path": "codebase/packages/RBesT",
  "confirm_status": "codebase confirmed",
  "confirm_evidence": {"where": "mac", "date": "2026-10-19", "command": "Rscript codebase/methods/A5_rmap/smoke_test.R", "package_version": "1.12-0", "summary": "…"},
  "simulation_validation_status": "partially validated",
  "validation_evidence": "engines/tests/testthat/test-reference-runs.R reproduces the RBesT vignette (binary)",
  "validation_by_endpoint": {"binary": "validated: engines tests + WOW paper simulations", "continuous": "validated: WOW paper simulations", "survival": "no code: no censored-likelihood rMAP exists"},
  "validation_summary_en": {"binary": "Reproduces the RBesT vignette's 8-study example; RBesT also used the standard way in our earlier simulation study.", "continuous": "…", "survival": "No implementation exists: no package has a censored-likelihood robust MAP."},
  "own_project_use": [{"project": "WAIC_gated (WOW, Biometrics R1)", "file": "rockfish:~/research_project/WAIC_gated/...", "commit": "…", "endpoints": ["binary", "continuous"], "scale": "…", "evidence": "…", "verdict": "STRONG"}],
  "metadata_status": "draft", "hyperparams_status": "draft",
  "own_project_summary": "（中文）Steve 自己的项目里用过什么、规模、算不算验证",
  "endpoint_gaps": {"binary": "（中文）无缺口：…", "continuous": "（中文）…", "survival": "（中文）没有任何包实现带删失似然的 rMAP …", "count": "（可选，不显示）"},
  "todos": {"binary": ["…"], "continuous": ["…"], "survival": ["…"], "general": ["不属于任何一个终点的待办"], "count": ["（可选，不显示）"]},
  "notes": "（中文）",
  "updated": "2026-10-20", "updated_by": "名字 + 做了什么"
}
```

Since 2026-10-20 (Steve): the explanatory fields (`chosen_reason`, `confirm_evidence.summary`, `validation_evidence`,
`own_project_summary`, `endpoint_gaps`, `todos`, `notes`) are written in plain-language Chinese, the way you would
explain them to a colleague: conclusion first, then why, then (for to-dos) what to do, where, and what counts as done.
Package, function and file names stay in English, numbers are copied exactly, and jargon is explained on first use.
`endpoint_gaps` and `todos` are keyed by endpoint (`binary` / `continuous` / `survival`, plus `general` for to-dos that
belong to no endpoint); the checklist shows one column per key, and `count` (out of version one) is kept but not shown.
Status values (`codebase confirmed`, `validated`, …) stay in English; the sheet's Legend tab explains them in Chinese.
`validation_summary_en` is the one explanatory field written in English, because the Borrowing Studio shows it.
These writing rules are for this checklist. The current target is a different table, the professor's minimum set (what
model each method fits and whether it takes covariates). Steve, 2026-12-20: 「呃，是的，我好像要求过，但是我们现在做的是另外一件事。我们现在是为了做老师是要说的那个 minimum sets，而且具体的每个方法是 run 什么 model，然后是否接受 covariance 那个 minimum sets 的那个表格来做的。现在又 target 又不太一样。」
The English wording before this change is in git history (commit `07bb283`).

`method_id` is the identifier in `src/dynborrow/register/methods.yaml` when the method is registered there, else `null`.

`claims` (since 2026-11-10, `CONTRIBUTING.md`) says who is working on what in the row, so that two people do not take the
same work: `who`, `github`, `endpoints` (left out = the whole row), `task`, `state` (`进行中` in progress, `待复核` on GitHub
and waiting for review on Steve's side, `暂停` paused), `recorded` (the date it was written down), and optionally `where`
(branch, commit or pull request) and `note`. The checklist shows them in its fourth column, 谁在做（认领）; whoever merges
the work removes the claim. Contributors edit `status.json` only; the checklist and the sheet are rebuilt on Steve's side
after a merge, and `tests/test_build_checklist.py` checks that every claim is complete.

## Status table (`status` branch, automatic)

On every push to main, and whenever a pull request is opened, updated or closed, the workflow
`.github/workflows/status.yml` runs `scripts/build_checklist.py` and `scripts/build_status_md.py` and publishes `STATUS.md`
(one row per method: validation per endpoint, register status, and who is working on it, i.e. the open pull requests that
change the row's folder; opening a PR is how a row is claimed, CONTRIBUTING.md) with `CHECKLIST.csv` / `CHECKLIST.xlsx` on the `status` branch:
https://github.com/SteveGaoQX/borrowing-dashboard/blob/status/STATUS.md. main is protected, so the workflow does not
commit there; the `status` branch holds only the generated files and is replaced on every run. Do not edit it.

## Shared copy (Google Sheet, no longer refreshed)

The Google Sheet below is no longer refreshed; the `status` branch above is the current copy.

The checklist replaces the earlier shared table: Google Sheet **"Borrowing method comparison"**
(https://docs.google.com/spreadsheets/d/1QGsNnYTjf3c9wTiRigmw4k3Eht4Yg1jCmzmZdTxuV50/edit), tabs Checklist / Legend / Tasks.
The repository is the source of truth: every change goes into `methods/<row>/status.json` (or `PAPERS.json`, `parked/README.md`),
then `uv run --with openpyxl python3 scripts/build_checklist.py`, commit, and refresh the sheet with File → Import → Upload
`codebase/CHECKLIST.xlsx` → "Replace current sheet" on each of the three tabs (or "Insert new sheet(s)" and delete the old
tabs). Alternatively `build_checklist.py --sheet DIR` writes `checklist/legend/tasks.html` (+ `.tsv`): put the HTML on the
clipboard and paste it into cell A1 of each tab; the paste keeps fills, the paper links and the line breaks inside cells
(then select all → Format → Wrapping → Wrap; set every column to 260 px and the short ones narrower — A:B 60, K:M 110,
O:P and U:V 120, Y:Z 110, AI:AJ 140 — through right-click on the column header → Resize columns; Sheets ignores widths in
pasted HTML; since 2026-11-10 the sheet has 37 columns, claims being D: when the column count changes, first insert the new
column in the sheet at the same place, so that the other columns keep their widths; then select rows 2:32 → right-click → Resize rows → specify 120 px, so a long cell does not stretch the whole row (the full text shows in the formula bar when the cell is selected); the frozen header row and columns A–C survive a clear). Never edit the Google Sheet by hand: the next refresh overwrites it. The table it replaced (8 rows: WOW and T-RECS
comparators, June 2026) is kept as the last tab, "Old table (2026-06)".

## Where the evidence comes from

- `stat_ai/borrowing_review/borrowing_methods_table.md` — the verified method × endpoint × paper/code table (row ids).
- `stat_ai/borrowing_review/platform_todo_draft.md` and `platform_todo_detail.md` — what is missing per row and the task split.
- `stat_ai/borrowing_review/sources.md` — canonical URL, version and model-defining files for every package.
- `src/dynborrow/register/methods.yaml` and `engines/tests/testthat/` — what the platform already runs and how it was validated.
