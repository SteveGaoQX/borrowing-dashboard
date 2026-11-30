# Dynamic Borrowing Dashboard (EN.553.734 final project 07)

An AI-agent-assisted dashboard that lets an analyst **configure, run, and compare methods for
borrowing historical / external control information** in a two-arm trial with one binary, continuous, or survival endpoint,
while keeping statistical correctness and provenance under deterministic control.

Current architecture and collaborator handoff: [Agent framework update, 15 November 2026](docs/updates/2026-11-15-agent-framework-update.md).

Method status table, rebuilt automatically after every push to main and every pull request change: [STATUS.md on the `status` branch](https://github.com/SteveGaoQX/borrowing-dashboard/blob/status/STATUS.md) (one row per method: validation per endpoint, register status, and who is working on it = the open pull requests that change its folder; the full checklist `CHECKLIST.csv` / `.xlsx` is on the same branch).

Team: Qiuxin Gao, Lang Lang, Sijia Zhu. Instructor brief: `docs/brief/07_AI_Agent_Dashboard_for_Dynamic_Borrowing.md`.

## What the dashboard does

| Layer | Role | Technology |
|---|---|---|
| Statistical engines | compute posteriors; the only place numbers come from | R package `engines/` (`borrowengines`): RBesT, BayesPPD, NPP, SAMprior, psrwe, bayesDP, own Stan program (commensurate) + analytic/quadrature reference implementations |
| Method register | what each method is, what it needs, how far it is validated | `src/dynborrow/register/methods.yaml` (versioned, stable IDs, status labels) |
| Orchestrator | validates inputs, runs engines through version-pinned adapters, records provenance, enforces gates | Python `dynborrow.engine` |
| Planning and explanation agents | choose tools, submit an analysis plan, and explain engine-derived results | Python `dynborrow.agent`; LangChain tool loops within LangGraph, using Codex/Claude Code subscription model transports |
| Dashboard | import data, browse catalogue, preview/confirm plan, compare results, sensitivity, export | Shiny for Python `dynborrow.app` |

Binary target quantities: control response rate `p_control` and the risk difference `p_treatment - p_control`.
Only configurations that estimate the same quantities are compared side by side.
Since 2026-10-26 also a continuous endpoint (control mean, mean difference; `docs/design/CONTINUOUS_ENDPOINT.md`) and since
2026-10-27 a survival endpoint (RMST difference at t\*, control RMST and survival at t\*, marginal log HR on request;
NO_BORROW, FULL_POOL, PP_FIXED, NPP and SURV_EXNEX; `docs/design/SURVIVAL_ENDPOINT.md`).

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

### Subscription model transports

`dynborrow.agent.adapters` provides a small structured-response interface to the official
Codex and Claude Code clients. `SubscriptionChatModel` uses this interface inside
the dashboard's LangChain agents; LangGraph manages review, execution, and explanation.
The former SDK/Gemini backends are retired. Install the locked Python dependencies
with `uv sync --locked --extra dev` before running the examples below.

Sign in using your own subscription with `codex login` and `claude auth login`, then run:

```bash
python scripts/smoke_adapters.py --provider all
# Or test just one client, optionally selecting an available model:
python scripts/smoke_adapters.py --provider codex --model <model-id>
python scripts/smoke_adapters.py --provider claude_code
```

Reports are saved under the gitignored `runs/adapter_smoke/`. A test passes only if
subscription authentication is confirmed, inference completes, and the returned JSON
matches both its schema and the freshly generated test input. These are live tests and
consume subscription usage; ordinary pytest tests use fake CLI responses.

```python
from dynborrow.agent.adapters import make_adapter

adapter = make_adapter("codex", timeout=180)  # or "claude_code"; optional model / cli_path
result = adapter.generate(
    instructions="Copy the endpoint from the context.",
    context={"endpoint": "binary"},
    output_schema={
        "type": "object",
        "properties": {"endpoint": {"type": "string"}},
        "required": ["endpoint"],
        "additionalProperties": False,
    },
)
if result.status == "ok":
    print(result.data)
else:
    print(result.error_code, result.error)
```

Both adapters use a fresh temporary working directory and pass context through stdin.
Codex runs read-only with user config, shell execution, apps, plugins, hooks, web search,
and subagents disabled. Claude runs in safe mode with built-in tools and MCP disabled;
`--bare` is intentionally avoided because it disables subscription login. The child
environment excludes API-key/provider overrides, and no API-billing fallback is attempted.
The official clients still own their internal runtimes and authentication; this is not a
raw-model API interface or a promise of identical model behavior. `model=None` uses the
client default; `model_usage` records actual model details when the client supplies them.
Per-provider defaults can be set in `.env`: `DYNBORROW_CODEX_MODEL`, `DYNBORROW_CODEX_EFFORT`,
`DYNBORROW_CODEX_CLI` and the same three for `DYNBORROW_CLAUDE_*`; the Codex CLI that ships inside
the macOS ChatGPT app is used when `codex` is not on PATH. The plan records the model that answered
(when the CLI reports it, as Claude Code does) and the requested effort.

Requires recent CLIs supporting the flags above (development clients: Codex
`0.167.0-alpha.4.1`, Claude Code `2.1.252`). Windows npm Claude launchers are resolved to
their native executable or Node entry point without a shell. For other unsupported
launcher layouts, pass the native executable as `cli_path`. Source documentation:
[Codex non-interactive mode](https://learn.chatgpt.com/docs/non-interactive-mode) and
[Claude Code programmatic usage](https://code.claude.com/docs/en/headless).

### Dashboard workflow

On the Data page, pick an example dataset, upload a dataset JSON, or upload one CSV table in the template layout
(one row per arm or per patient; checked row by row and converted; see `docs/DATA_TEMPLATE.md`). On the Plan page,
choose **Codex** or **Claude Code**, optionally enter a model, and draft a request. The planning agent starts from the
platform's recommended plan (every method that can run on the dataset, from `screening.comparison_plan`) and edits it
to the request. Review the configuration table and questions, submit corrections
if needed, enter your name, then click **Confirm plan and run engines**. The Results
page fills as engines finish; the verified explanation follows automatically.
**Regenerate explanation** retries that step without repeating the engines.
Provider/model changes apply to the next draft; an existing task keeps its adapter.

The dashboard uses `build_workflow` through `WorkflowSession`, with background
workers and duplicate-action guards. All registered, compatible binary, continuous
and survival methods retain the existing gates and execution routing. Plans built by
code (the compare-all mode, saved runs) use the same graph review and execution path. Results, plots,
sensitivity analysis, provenance and exports reuse the existing views. The previous
Claude SDK and Gemini runtime paths and dependencies have been removed.

```bash
uv sync --locked --extra dev
python -m uvicorn dynborrow.app.app:app --host 127.0.0.1 --port 8766
```

On Windows, use `.venv\Scripts\python.exe`. Set `DYNBORROW_RSCRIPT` if R is not on
PATH. Use the pinned R library for package engines; the lightweight setup below
supports the analytic smoke example. CLI subscription logins must be available to
the account running the dashboard.

### Minimal LangGraph example

`src/dynborrow/agent/workflow.py` runs LangChain `create_agent` loops inside this LangGraph lifecycle:

```text
planning agent <-> tools -> analyst review -> run_plan -> explanation agent <-> tools
       ^                         |
       +------ corrections ------+
```

The bundled task compares `NO_BORROW`, `FULL_POOL`, and `PP_FIXED` (`a0=0.5`)
on `synthetic_conflict_v1`. It reuses `PlanningToolbox`, the existing plan schema,
`run_plan` and the R engines, then `ExplanationToolbox` to fill and verify numeric
references. No statistical calculations are delegated to the model. LangGraph
owns review and execution. Each LangChain agent chooses tools, observes results,
and repairs rejected submissions, with at most three submissions and 24 model calls per stage;
subscription/authentication failures stop immediately; a tool call whose arguments are not valid JSON goes back
to the model, at most twice. When some configurations fail, the explanation covers the successful ones and names the
failed ones; only a run in which every configuration failed stops before explanation. The explanation check verifies
numeric references, not every prose claim.

The agents use `SubscriptionChatModel` (`BaseChatModel.bind_tools`) over Codex or
Claude Code subscription transports. The CLIs return tool decisions; LangChain
executes tools and retains message history. CLI-native tools remain disabled.
This is a structured-JSON bridge, not the providers' native API tool-calling protocol.

The harness exposes the existing planning tools and explanation tools (including
`calculate`), plus `list_files`, `read_file`, `search_files`, `write_file`, and
`edit_file`. Sources/docs are readable under `project/`; files under `workspace/`
are editable with content-hash checks. Each task's workspace lives under
`runs/agent-workspaces/`. Files are UTF-8 text, limited to 256 KB; this is not a
PDF/Office loader or a general shell. The selected dashboard dataset stays authoritative.
Custom LangChain tools can be passed through `build_workflow(external_tools=[...])`.

### Statistical methods and external MCP tools

The standalone local MCP server reuses the method registry and engine runner:

```bash
python -m dynborrow.mcp.server
```

It exposes `list_statistical_methods`, `get_statistical_method`, and
`validate_analysis_plan` for inline datasets. To connect it to the dashboard, set
`DYNBORROW_MCP_CONFIG=config/mcp.example.json` before starting the dashboard.
`${PYTHON}` in that config selects the dashboard's Python environment;
`${PROJECT_ROOT}` is also supported. Add servers using a FastMCP connection object
(stdio command/args or HTTP URL) and an explicit `tools` allowlist. Exposed names
are `mcp__<server>__<tool>`. The application does not import Codex desktop's MCP
connections automatically. Missing servers or tools fail the stage explicitly.
Configure only trusted servers: stdio servers are local programs, and an enabled
external tool can access the resources its server permits.

The default statistics server cannot execute or approve plans. A trusted host can
bind a confirmed plan and dataset at startup:

```bash
python -m dynborrow.mcp.server --approved-plan runs/<run>/plan.json --dataset runs/<run>/dataset.json
```

That instance additionally exposes `run_approved_analysis()` with no model-supplied
plan arguments. It checks the confirmation hash and all execution gates, runs the
bound plan, and returns the same cached record for repeated calls during its lifetime.
The dashboard continues to execute approved plans directly through its existing
runner; MCP is an additional interface to the same engines.

MCP support uses LangChain's current `langchain.mcp.MCPAdapter` (beta); exact versions
are recorded in `uv.lock`. See the [LangChain agent documentation](https://docs.langchain.com/oss/python/langchain/agents)
and [MCP documentation](https://docs.langchain.com/oss/python/langchain/mcp).

After installing the Python dependencies and restoring the R library as below:

```bash
python scripts/smoke_workflow.py --provider codex
python scripts/smoke_workflow.py --provider claude_code
# Noninteractive: approve only the bundled task's exact statistical specifications.
python scripts/smoke_workflow.py --provider codex --confirm
# Also require successful filesystem and local statistics MCP calls:
python scripts/smoke_workflow.py --provider codex --confirm --exercise-harness
```

The script prints the draft and accepts confirmation, rejection, or a correction.
`--confirm` refuses drafts that change the example specifications or leave missing
specifications unresolved; advisory review notes are still printed. Use `--model`
to choose a client-supported model, `--timeout` to bound each
adapter call, and `--rscript PATH` if R is not on PATH. This example forces local
execution. Reports, generated plans, engine results and adapter traces are written
under `runs/workflow_smoke/` (gitignored).

For an inexpensive Windows smoke test without restoring the full Stan/R library,
install only the pinned `jsonlite` version into a local library. Optional RBesT ELIR
metrics will be unavailable; engine warnings and null metrics are preserved.
Use these environment settings only in the terminal running the analytic example:

```powershell
$rscript = 'C:\Program Files\R\R-4.5.1\bin\Rscript.exe'  # adjust for your installation
New-Item -ItemType Directory -Force runs/r-library | Out-Null
$env:R_LIBS_USER = (Resolve-Path runs/r-library).Path
& $rscript --vanilla -e 'install.packages("jsonlite", lib=Sys.getenv("R_LIBS_USER"), repos="https://cloud.r-project.org", type="binary")'
$env:RENV_CONFIG_AUTOLOADER_ENABLED = 'false'
$env:RENV_CONFIG_USER_PROFILE = 'false'
.\.venv\Scripts\python.exe -X utf8 scripts/smoke_workflow.py --provider codex --confirm --rscript $rscript
```

To embed the graph, call `build_example_workflow(adapter, dataset)`, then
`graph.invoke({"request": EXAMPLE_REQUEST}, {"configurable": {"thread_id": "unique-id"}})`.
Read `graph.get_state(config).interrupts[0].value` for the draft and its hash; resume
the same graph/config with `Command(resume={"approved": True, "confirmed_by": "name",
"plan_hash": review["plan_hash"]})`, or `{"correction": "..."}`. Confirmation is
bound to the reviewed plan hash. The graph strips model-supplied confirmations.

The smoke builder limits the graph to the binary example's three methods; the dashboard
uses the full catalogue. Both use in-memory checkpoints. Restarting the process loses
pending review state; the JSON report is an audit artifact, not a durable checkpoint.
Provider-native tools stay disabled: graph nodes
call project tools explicitly, passing their outputs to the adapters. Plans travel
as a `plan_json` string inside the clients' structured output envelope, then undergo
the project's full schema and semantic validation; this avoids duplicating the
project schema in provider-specific formats.

### Dashboard and engines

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

The agent uses the official CLI subscription login stores. API credentials are not a
fallback. Never commit credentials or login files.

## Teammates: three steps

1. **Laptop.** Clone, create the Python env (two lines above), copy `.env.example` to `.env`. Everything except the R engines
   runs here: dashboard, agent, benchmark, docs. The agent needs a logged-in Codex or Claude Code CLI.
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
