# Dynamic Borrowing Dashboard (EN.553.734 final project 07)

An AI-agent-assisted dashboard that lets an analyst **configure, run, and compare methods for
borrowing historical / external control information** in a two-arm trial with one binary endpoint,
while keeping statistical correctness and provenance under deterministic control.

Team: Qiuxin Gao, Lang Lang, Sijia Zhu. Instructor brief: `docs/brief/07_AI_Agent_Dashboard_for_Dynamic_Borrowing.md`.

## What the first version does (binary endpoint, two arms)

| Layer | Role | Technology |
|---|---|---|
| Statistical engines | compute posteriors; the only place numbers come from | R package `engines/` (`borrowengines`): RBesT, BayesPPD, NPP, SAMprior, psrwe, bayesDP, own Stan program (commensurate) + analytic/quadrature reference implementations |
| Method register | what each method is, what it needs, how far it is validated | `src/dynborrow/register/methods.yaml` (versioned, stable IDs, status labels) |
| Orchestrator | validates inputs, runs engines through version-pinned adapters, records provenance, enforces gates | Python `dynborrow.engine` |
| Planning agent | turns an analyst request into a **structured analysis plan** (never computes) | Python `dynborrow.agent`; backends: Claude Agent SDK (development/testing, subscription auth) and Gemini (end-user default) |
| Dashboard | import data, browse catalogue, preview/confirm plan, compare results, sensitivity, export | Shiny for Python `dynborrow.app` |

Target quantities: control response rate `p_control` and the risk difference `p_treatment - p_control`.
Only configurations that estimate these same quantities are ever compared side by side.
Since 2026-10-26 also a continuous endpoint (control mean, mean difference; `docs/design/CONTINUOUS_ENDPOINT.md`) and since
2026-10-27 a survival endpoint (RMST difference at t\*, control RMST and survival at t\*, marginal log HR on request;
NO_BORROW, FULL_POOL, PP_FIXED and SURV_EXNEX; `docs/design/SURVIVAL_ENDPOINT.md`).

## Non-negotiables (from the brief and the course)

1. **Engines compute, the agent coordinates and explains.** No number shown in the UI is produced by an LLM.
2. **Plan preview before execution.** A plan is executed only after an analyst confirms it; the confirmed plan and the
   executed calls are recorded and compared.
3. **Missing information blocks execution.** Unspecified fields are listed as `missing_specifications`; the agent never fills them silently.
4. **Same-quantity comparisons only.** Interval types, borrowing weights, and effective-sample-size definitions are labelled;
   different definitions are never pooled into one column.
5. **Provenance on every result.** Dataset hash, configuration hash, seed, package versions, warnings, runtime.
   A change to the inputs invalidates affected results.
6. **Visible support boundaries.** Methods carry one of: `ready`, `validation_pending`, `implementation_needed`,
   `research_extension`, `deferred`. Only `ready` methods are in the executable set.

## Repository layout

```
engines/            R package borrowengines + renv.lock (statistical engines, validation tests)
src/dynborrow/      Python package: schemas/, register/, engine/, agent/, sim/, app/, validation/
benchmark/          annotated analyst requests for agent evaluation (answers kept out of agent retrieval)
examples/           example datasets (synthetic + package examples) and reproducible example runs
docs/               architecture decisions (ADR-*), brief, slides
codebase/           one folder per borrowing method with its vendored code, smoke test and status (Prof. Xu, 2026-10-19);
                    packages/ = source snapshots + pinned CRAN tarballs, CHECKLIST.csv = the shared status table, ROUND1_FINDINGS.md
```

## Quick start (development)

```bash
# Python (uv)
uv venv --python 3.13 .venv && uv pip install -e ".[dev]"
# R engines (renv restores the pinned library)
Rscript -e 'setwd("engines"); renv::restore()'
# self-test: analytic checks + package round trips
.venv/bin/pytest -q
Rscript -e 'setwd("engines"); testthat::test_local()'
# dashboard
.venv/bin/shiny run --port 8766 dynborrow.app.app:app
```

LLM credentials are read from the environment only (`ANTHROPIC_*` is not needed for the Claude Agent SDK backend when the
Claude Code CLI is logged in; `GEMINI_API_KEY` for the Gemini backend). Never commit keys.

## Teammates: three steps

1. **Laptop.** Clone, create the Python env (two lines above), copy `.env.example` to `.env`. Everything except the R engines
   runs here: dashboard, agent, benchmark, docs. The agent needs a logged-in `claude` CLI or `GEMINI_API_KEY` in `.env`.
2. **Rockfish** (group `yxu70`, your own clone, once):
   ```bash
   cd /scratch4/yxu70/$USER && git clone git@github.com:SteveGaoQX/borrowing-dashboard.git && cd borrowing-dashboard
   sbatch rockfish/setup_env.slurm      # builds your own R library with the cluster's R 4.4.1 and runs the tests (~45 min; log in rockfish/logs/)
   # the group's /scratch4 file quota is nearly full (97% on 2026-11-10) and an R library is about 21,000 files: ask Steve first
   sbatch rockfish/run_tests.slurm      # later, after every git pull: must end with "0 failed, 0 errors"
   ```
3. **Connect them.** In the laptop `.env`: `DYNBORROW_DEFAULT_SITE=rockfish`, `DYNBORROW_ROCKFISH_HOST=<your ssh alias>`,
   `DYNBORROW_ROCKFISH_PROJECT=/scratch4/yxu70/<user>/borrowing-dashboard`, `DYNBORROW_ROCKFISH_JOBS=/scratch4/yxu70/<user>/borrowing-jobs`.
   Engine runs from the dashboard or `scripts/` then execute on the cluster and come back with the Slurm job id in the provenance.

Rules: code changes go through GitHub: claim the work in the checklist, then branch, push, open a pull request; Steve's
side tests it on Rockfish, reviews it and merges (`main` is protected). The steps, what to update with each sync and how
specific it has to be: `CONTRIBUTING.md` (in Chinese). On the cluster only `git pull`, never edit in place;
`/scratch4/yxu70/qgao13/borrowing-dashboard` is Steve's laptop mirror, read-only for everyone else. Details: `rockfish/README.md`.

## Method collection (Lang Lang, Sijia Zhu)

Claim a row before starting (column 谁在做 of the checklist, `CONTRIBUTING.md`). Start from `codebase/README.md` (the
contract), `codebase/CHECKLIST.csv` (status per method, Yao Zhao's columns) and the
TODO list in each `codebase/methods/<row>/README.md`. Smoke tests run with `Rscript codebase/methods/<row>/smoke_test.R`
(on the Mac without compiling anything; Stan-dependent rows on Rockfish under `rockfish/env.sh`). Nothing in
`codebase/packages/` is edited by hand: it is a snapshot (`scripts/vendor_packages.py`).

## Handoff

Starting in a fresh session (local or cloud)? Read `docs/HANDOFF.md` and run `bash scripts/bootstrap_cloud.sh`.

## Status

See `docs/STATUS.md` for the current state of each deliverable and `docs/ADR-001-architecture.md` for the design decisions.
