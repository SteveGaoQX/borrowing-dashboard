# Dynamic Borrowing Dashboard Agent Framework Update

Date: 15 November 2026, America/New_York. Audience: project collaborators and their AI coding agents.

The dashboard now uses **LangChain agents to choose and call tools, LangGraph to manage the analysis lifecycle, and the existing Python/R engines to compute statistical results**. Codex and Claude Code remain available through the user's coding subscriptions. Their CLIs supply model responses; their native tools do not run the project workflow.

This report covers the implemented migration, current project scope, evidence from verification, and the entry points for continuing development. Read sections 1–4 for the design, sections 5–8 for implementation details, and sections 9–12 for verification and handoff.

**Repository snapshot:** developed from branch `Yao` at base HEAD `d21ccd6` and packaged on branch `langchain-agent-pipeline`. The base commit alone does not contain the migration; use the new branch for the implementation and this report. This is an implementation handoff, not an announcement that the changes have merged into `main`.

## 1. Project scope

The product is an analyst-facing dashboard for configuring, running, and comparing statistical methods that borrow historical or external control information in a two-arm trial. It supports one selected endpoint per analysis:

| Endpoint | Main analysis quantities | Engine foundation |
|---|---|---|
| Binary | Control response probability and treatment-minus-control risk difference | Beta/binomial reference calculations and package implementations |
| Continuous | Control mean and treatment-minus-control mean difference | Normal reference calculations and supported package implementations |
| Survival | RMST and survival at the specified horizon; marginal log hazard ratio where supported | Piecewise exponential/Gamma reference calculations and the survival borrowing engine |

The dashboard already provides dataset loading and validation, a method catalogue, plan review, results and plots, sensitivity analysis, simulation features, provenance, and exports. This migration changes how the agent reasons and uses tools. It reuses those product views, schemas, statistical implementations, and execution routes.

The implemented agent task is still **analysis planning followed by approved execution and result explanation**. A general autonomous research assistant, automatic development of new statistical engines, and an agent-directed operating-characteristics design pipeline are outside this implemented task chain. Existing simulation and manual sensitivity controls remain separate deterministic features.

## 2. What changed

The work proceeded through a subscription-adapter integration and a small fixed workflow before adding the current agent harness. Only the final design below should guide new agent work.

| Area | Earlier implementation | Current implementation |
|---|---|---|
| Provider integration | Claude SDK and Gemini backend modules | `CodexAdapter` and `ClaudeCodeAdapter`, using subscription CLI authentication |
| Agent behavior | The interim graph called read tools itself and asked the model for a final structured response | LangChain `create_agent` lets the model select a tool, observe its result, and decide the next action |
| Tool-call interface | Project-specific generation calls | `SubscriptionChatModel`, implementing LangChain `BaseChatModel` and `bind_tools` |
| Task orchestration | Earlier orchestrator/backend paths | LangGraph planning → review → execution → explanation lifecycle |
| File access | No application-owned agent filesystem tools in the interim workflow | Read/search project sources and documentation; create/read/edit task workspace files |
| Statistical tools | Existing planning and explanation functions | The same functions wrapped as LangChain tools; `calculate` is enabled in the explanation loop |
| External integration | Retired SDK-specific MCP wrapper and a single-method prototype | Configurable MCP client connections, injected Python tools, and a standalone statistics MCP server |
| Dashboard | Earlier provider and orchestration controls | Codex/Claude Code selection, background workflow sessions, shared review/results views, tool traces, and task workspace location |
| Verification | Earlier backend-specific checks | Subscription adapter tests, actual LangChain loop tests, MCP integration tests, workflow/session regressions, and live subscription smoke tests |

The retired files are `src/dynborrow/agent/backends/{base,claude_sdk,gemini,__init__}.py` and `src/dynborrow/mcp/sdk_server.py`. The previous Claude SDK and Gemini runtime dependencies were removed. They are not fallback routes.

The small `src/dynborrow/mcp/method_tools.py` RMAP prototype remains available as historical/per-method infrastructure. The new general statistics MCP server is `src/dynborrow/mcp/server.py`; the two should not be confused.

The statistical methods were not reimplemented during this migration. Engine dispatch, parameter validation, dataset checks, result schemas, and provenance remain in their existing modules. `DYNBORROW_RSCRIPT` was added as an executable override for machines where R is not on `PATH`.

## 3. Architecture and ownership

```mermaid
flowchart TD
    UI[Shiny dashboard] --> SESSION[WorkflowSession]
    SESSION --> PLAN[Planning agent]
    PLAN <--> PT[Planning tools and file or external tools]
    PLAN -->|Accepted draft| REVIEW[LangGraph review interrupt]
    REVIEW -->|Analyst correction| PLAN
    REVIEW -->|Approve matching plan hash| RUN[Python run_plan]
    RUN --> R[R dispatcher and statistical engines]
    R --> RECORD[Validated results and RunRecord]
    RECORD --> EXPLAIN[Explanation agent]
    EXPLAIN <--> ET[Result tools and calculate and submit_explanation]
    EXPLAIN -->|Verified references| VIEWS[Existing results and explanation views]
    PLAN -. model calls .-> MODEL[SubscriptionChatModel]
    EXPLAIN -. model calls .-> MODEL
    MODEL --> CLI[Codex or Claude Code CLI]
    PT -. optional .-> MCP[Configured MCP servers]
    ET -. optional .-> MCP
```

In plain language: the model chooses useful actions; the harness makes the tools available and records their outcomes; the lifecycle graph decides when an analysis may proceed; the statistical engines produce the results.

| Layer | Owns | Does not own |
|---|---|---|
| Dashboard and `WorkflowSession` | Analyst input, provider selection, review actions, background work, UI state | Statistical formulas or model inference |
| Outer LangGraph | State transitions, review pause/resume, approved-plan integrity, execution/explanation ordering | Open-ended model reasoning |
| LangChain harness | Model/tool iteration, tool observations, termination budgets, tracing | Analyst approval or statistical estimates |
| Subscription chat-model bridge | Message/tool-schema serialization and conversion into `AIMessage.tool_calls` | Tool execution |
| Subscription CLI adapter | Authentication, process invocation, structured response validation, timeout/error reporting | Project file operations or the application tool loop |
| Registry and Python/R engines | Method compatibility, parameters, execution, numerical outputs, provenance | Choosing an analyst's goals |

Planning and explanation are two role-specific agent invocations using the same selected provider. They are not a multi-agent team. Their prompts and toolboxes differ, and each invocation has its own message history. The outer graph carries the plan, corrections, run record, and explanation between stages.

## 4. The complete task chain

1. **Select the dataset and provider.** `WorkflowSession` owns a dataset snapshot, adapter, graph, and unique thread ID. Provider/model changes in the UI apply to the next draft, not an already running task.
2. **Draft through tools.** The planning agent receives the request, plan schema, previous draft/corrections where applicable, and available tool definitions. It chooses its own dataset and method reads. `submit_plan` invokes the existing validation logic. Host code forces draft status, removes model-supplied confirmation, and preserves the analyst's request.
3. **Pause for review.** An accepted draft reaches a LangGraph `interrupt`. Blocking missing specifications require clarification. Corrections return to planning. Rejection cancels the task. Approval requires an analyst name, no blocking omissions, and the hash of the reviewed plan.
4. **Execute deterministically.** The graph verifies that the plan still matches its approval and calls `run_plan`. The runner checks contracts and dataset identity, resolves parameters, expands configurations and sensitivity settings, selects execution sites, invokes engines, and records results. If some configurations fail, the run still goes on to explanation: the explanation covers the successful ones and names the failed ones (changed 2026-11-17, Steve's decision; see section 13). Only a run in which every configuration failed stops before explanation.
5. **Explain through tools.** The explanation agent reads the executed results and method documentation. It may call `calculate` for supported differences, ratios, or percent changes. It submits prose with `{{reference}}` placeholders; the host fills values and validates references.
6. **Publish and retain artifacts.** Engine results become available before explanation finishes. Regenerating an explanation reuses the successful run. A changed plan must be reviewed again before another execution.

The deterministic example builder enters through `load_plan` and then uses the same review/execution path. `build_example_workflow` intentionally permits only the three inexpensive analytic binary methods. The dashboard's `build_workflow` supports the wider compatible registry.

Default budgets are **24 model calls and three submissions per agent stage**, with one tool call per model response. Accepted submission ends the loop; rejected submissions provide feedback. Provider errors stop the stage rather than silently switching providers. The subscription generation timeout defaults to 180 seconds per call. MCP connection/discovery waits are bounded at 30 seconds and MCP tool calls at 60 seconds. These are separate bounds, not an overall task deadline.

## 5. Model adapters and tool harness

### Subscription model interface

`SubscriptionChatModel.bind_tools` serializes the exposed tool definitions. Each model turn receives the message history and those definitions. The CLI returns an envelope of this form:

```json
{
  "content": "",
  "tool_calls": [
    {"name": "get_method_doc", "arguments_json": "{\"method_id\":\"PP_FIXED\"}"}
  ]
}
```

The bridge validates the requested tool name and arguments, assigns a call ID, and produces a LangChain `AIMessage`. LangChain executes the tool and supplies a `ToolMessage` on the next turn. This is a structured-JSON tool-call bridge, not the providers' native API tool-calling protocol.

Both CLI adapters use fresh temporary working directories, disable their native tool capabilities, and verify the corresponding subscription login. The application does not extract subscription tokens or silently switch to API billing. CLI startup/authentication occurs for each model call; message history is maintained by the application rather than a persistent CLI conversation.

Only Codex and Claude Code are wired into the dashboard. Supporting a direct API model or another LangChain chat model requires an explicit model-construction change; selecting an arbitrary provider string is not currently supported.

### Available tools

| Agent scope | Tools | Purpose |
|---|---|---|
| Planning | `describe_dataset`, `list_methods`, `get_method_doc` | Understand the selected data and executable method options |
| Planning | `validate_plan`, `submit_plan` | Check and submit the structured analysis plan |
| Explanation | `get_results`, `get_method_doc` | Read engine-derived facts and their definitions |
| Explanation | `calculate`, `submit_explanation` | Compute supported derived quantities and validate referenced prose |
| Both roles | `list_files`, `read_file`, `search_files` | Inspect permitted UTF-8 text files |
| Both roles | `write_file`, `edit_file` | Create or edit task-owned files |
| Both roles when configured | Injected LangChain tools; `mcp__<server>__<tool>` | Use explicitly supplied external capabilities |

`project/` is a read-only mount of `src/`, `docs/`, `engines/`, `codebase/`, `README.md`, and `pyproject.toml`, with hidden/dependency paths excluded. `workspace/` is a task-specific writable directory, normally `runs/agent-workspaces/<id>/`. Overwriting requires the current content hash; editing requires exactly one matching text occurrence. Files are limited to 256,000 bytes, and individual reads/searches have bounded output.

Reading a different dataset file does not replace the dashboard's selected dataset. There is no general shell tool, arbitrary project-source editing, PDF/Office parser, or automatic import of desktop-app tools. Workspace notes are model-authored artifacts and do not inherit the numerical verification applied to the structured results/explanation view.

External tools are supplied through `build_workflow(external_tools=[...])`. They share the agent's trace and name namespace. Their implementations determine their authority: the built-in filesystem restrictions are not an operating-system sandbox around arbitrary Python or MCP tools.

## 6. MCP integration and the statistics server

### Client connections

`DYNBORROW_MCP_CONFIG` selects a JSON configuration; a relative path is resolved from the repository root. Each server has a FastMCP connection object and an explicit nonempty tool allowlist. `${PYTHON}` expands to the running Python interpreter and `${PROJECT_ROOT}` to this checkout. Without configuration, no external MCP tools are loaded.

The supplied `config/mcp.example.json` connects to the project's local statistics server using stdio:

```json
{
  "servers": {
    "statistics": {
      "connection": {
        "command": "${PYTHON}",
        "args": ["-m", "dynborrow.mcp.server"]
      },
      "tools": [
        "list_statistical_methods",
        "get_statistical_method",
        "validate_analysis_plan"
      ]
    }
  }
}
```

LangChain `MCPAdapter` discovers the tools and the harness exposes only the allowlisted names, prefixed with the configured server name. Connections are opened for each agent stage. A missing server or configured tool fails that stage explicitly. The same configuration mechanism accepts HTTP MCP connections; the completed integration tests exercised local stdio and in-process servers, not a third-party authenticated HTTP service.

### Statistical methods exposed through MCP

The default `python -m dynborrow.mcp.server` exposes discovery and validation:

- `list_statistical_methods()` returns catalogue readiness, endpoints, and engine options.
- `get_statistical_method(method_id)` returns the existing method documentation and parameter schema.
- `validate_analysis_plan(plan, dataset)` reuses `PlanningToolbox` for inline datasets. Participant-file datasets must use dashboard validation.

A trusted host can additionally bind one confirmed plan and dataset at server startup:

```text
python -m dynborrow.mcp.server --approved-plan <confirmed-plan.json> --dataset <dataset.json>
```

That instance exposes `run_approved_analysis()` without accepting model-supplied plan arguments. The server snapshots the bound inputs, checks the confirmation hash and execution gates, and invokes the same `run_plan` used by the dashboard. Repeated calls return the cached run within that server instance. Restarting the server does not preserve this cache.

The binding is a trusted host operation. A matching hash establishes input integrity, not an authenticated user's identity or a signed approval. Do not treat a client-created `status: confirmed` JSON object as independent authorization to bind an execution server.

**The dashboard still dispatches approved analyses directly through Python.** MCP is another interface to the same statistical layer, not a mandatory extra hop for each engine call. The default MCP example deliberately does not expose execution.

## 7. Statistical engines retained

The current analyst-facing register contains **21 methods, of which 12 have status `ready`**. Compatibility further depends on the dataset, estimand, parameters, endpoint, and installed runtime.

| Ready method | Registered endpoints | Implementation options |
|---|---|---|
| `NO_BORROW`, `FULL_POOL` | Binary, continuous, survival | Analytic reference family with borrowing weights zero and one |
| `PP_FIXED` | Binary, continuous, survival | Analytic reference; BayesPPD alternative for binary |
| `NPP` | Binary, continuous, survival | Quadrature reference; BayesPPD/NPP alternatives for binary |
| `RMAP` | Binary, continuous | RBesT |
| `SAM` | Binary, continuous | SAMprior with supporting RBesT operations |
| `PSCL` | Binary, continuous | psrwe propensity-score composite likelihood |
| `PS_SAM` | Binary, continuous | Propensity-score and SAMprior implementation |
| `COMMENSURATE` | Binary, continuous | rstan; binary psborrow2 cross-check; continuous quadrature |
| `SURV_EXNEX` | Survival | Registered engine `survborrowpaper`, backed by rjags/JAGS |
| `DISCOUNT_PRIOR` | Binary, continuous | Analytic reference; binary bayesDP alternative |
| `TEST_THEN_POOL` | Binary, continuous | Existing frequentist analytic implementation |

Consult the registry for parameter defaults and engine-specific restrictions rather than inferring that every engine supports every endpoint in its method row. The propensity-score routes require suitable participant data. `ready` is a catalogue status, not evidence that dependencies are installed on a particular machine or that this migration reran every numerical validation.

The dispatch chain is `run_plan` → configuration envelopes → `run_one` → local `Rscript engines/exec/run.R` or the existing Rockfish runner → `engines/R/90_run.R`. The common result schema carries estimates, interval types, borrowing definitions, diagnostics, and provenance.

Routing uses registry metadata plus `DYNBORROW_DEFAULT_SITE`, `DYNBORROW_FORCE_SITE`, and local Stan/JAGS availability flags. Changing the LLM provider does not change the statistical formula or execution site for an otherwise identical approved plan.

## 8. Source map and saved state

All paths below are relative to the repository root so another checkout can use this map.

| Responsibility | Source |
|---|---|
| Lifecycle graph, approval integrity, execution ordering | `src/dynborrow/agent/workflow.py` |
| LangChain agent construction, tool wrappers, budgets and tracing | `src/dynborrow/agent/harness.py` |
| LangChain model and tool-call bridge | `src/dynborrow/agent/adapters/chat_model.py` |
| Subscription authentication and CLI subprocesses | `src/dynborrow/agent/adapters/subscription_cli.py` |
| Role instructions | `src/dynborrow/agent/prompts/planning_system.md`, `explanation_system.md` |
| Statistical planning and explanation tools | `src/dynborrow/agent/tools.py`, `explain.py` |
| File mounts and operations | `src/dynborrow/agent/workspace.py` |
| MCP configuration/discovery and server | `src/dynborrow/agent/mcp_tools.py`, `src/dynborrow/mcp/server.py` |
| Dashboard session lifecycle and background operations | `src/dynborrow/agent/orchestrator.py` |
| Provider controls, review/results UI and trace display | `src/dynborrow/app/app.py` |
| Method support and parameter contracts | `src/dynborrow/register/methods.yaml`, `src/dynborrow/schemas/` |
| Engine gates, execution and remote routing | `src/dynborrow/engine/runner.py`, `remote.py`, `engines/exec/run.R`, `engines/R/90_run.R` |
| Reproducible Python dependency set | `pyproject.toml`, `uv.lock` |

`WorkflowState` includes the request, corrections, status/error, plan, approved hash, submission counters, execution record, explanation, trace, and workspace location. LangGraph uses `InMemorySaver`; pending review state does not survive a server restart. Successful saved runs can be loaded explicitly for explanation, but this is not automatic recovery of a pending graph.

The runner saves `plan.json`, `dataset.json`, `record.json`, configuration envelopes/results, and stderr logs under the run directory. The session also writes `workflow.json` after a run record exists. Draft-only sessions are therefore not universally persisted by the dashboard. Smoke scripts save their workflow report separately, including a draft-stage report.

Traces include tool names, arguments/results, model responses, available usage metadata, and timings. The top-level stage `usage` field is the last model call's usage, not a total cost calculation; individual call records are retained. They can contain data supplied to the agent and should be reviewed before sharing.

## 9. Verification and its limits

Verification below was completed during implementation on 15 November 2026. This report update does not represent a new run of the full statistical test suite.

| Check | Observed result | Scope |
|---|---|---|
| Final agent/workflow/session regression run | 49 passed | Real LangChain loops with scripted model responses; file boundaries; external Python tool; MCP stdio/in-process behavior; approval, correction and session lifecycle |
| Earlier combined adapter/workflow/explanation run | 77 passed, 2 deselected | Included adapter and explanation tests before two additional filesystem cases were added; overlaps with the 49 above |
| Codex subscription harness smoke | Complete; 12 planning calls, 3 explanation calls | File read/write/edit, statistics MCP call, approved three-engine execution, 24 verified numeric references |
| Claude Code subscription harness smoke | Complete; 11 planning calls, 2 explanation calls | Same chain, 33 verified numeric references |
| Direct approved execution through statistics MCP | Three successful engine results; repeated call reused run ID | Actual analytic R execution through `run_approved_analysis` |
| Static/startup checks | Ruff passed for the new harness modules; imports/compilation passed; dashboard HTTP 200 | Does not establish full browser or full engine coverage |

The two deselected checks were `test_references_carry_definitions_intervals_and_widths` and `test_calculate_refuses_what_cannot_be_computed_or_compared` in `tests/test_explain.py`. They depend on ELIR metrics from RBesT, which is absent from the lightweight local R setup. They remain meaningful checks for a full R installation; do not remove their assertions to accommodate this machine.

The live analytic smoke used R 4.5.1 and a local jsonlite library. Stan, JAGS, the wider package engines, and Rockfish were not revalidated by these smoke runs. Earlier benchmark scores and numerical-validation counts in historical documents belong to their original runtime and date; they are not a benchmark result for this new agent framework.

Local evidence, normally ignored by Git:

- Codex: `runs/workflow_smoke/codex-fbaafe18/workflow.json`.
- Claude Code: `runs/workflow_smoke/claude_code-e1f25bae/workflow.json`.
- MCP engine execution: `runs/mcp_smoke/20261115T184339-498b22/record.json`.

Claude's smoke command initially reported a failure because its note contained additional Markdown around the requested edit. Inspection confirmed all required calls and the correct edit; `check_harness` was corrected to test the requested phrase replacement, and both saved reports passed that check. A relative output-path issue found in the direct MCP engine test was also fixed and the engine test rerun successfully.

These evidence files will not automatically appear in a collaborator's clone. Rerun the scripts or explicitly share reviewed artifacts when evidence is needed elsewhere.

## 10. Starting and checking the revised framework

Run commands from the repository root. The locked environment currently contains LangChain 1.5.0, langchain-core 1.8.1, LangGraph 1.2.22, and FastMCP 4.2.0. Use `uv.lock` rather than independently upgrading them; `langchain.mcp` is a beta integration.

```text
uv sync --locked --extra dev
codex login
claude auth login
```

Sign in on the machine/account running the dashboard. Never copy credentials into the repository. Full engine support also needs the R environment described in the README and existing platform handoff notes.

For Windows PowerShell:

```powershell
$env:PYTHONUTF8 = '1'
$env:DYNBORROW_MCP_CONFIG = 'config/mcp.example.json'
# Set this only if Rscript is not already discoverable; adapt to the local installation.
$env:DYNBORROW_RSCRIPT = 'C:/Program Files/R/R-4.5.1/bin/Rscript.exe'
.venv/Scripts/python.exe -m uvicorn dynborrow.app.app:app --host 127.0.0.1 --port 8766
```

On macOS/Linux, use `.venv/bin/python` and set the same environment variables using the shell's normal syntax. In the commands below, `python` means this project's virtual-environment interpreter: activate it first or substitute `.venv/Scripts/python.exe` on Windows or `.venv/bin/python` on macOS/Linux. In the UI, choose Codex or Claude Code, draft a task, review/correct it, enter the analyst name, and confirm. The existing activity view shows tool calls and the task file location.

The core agent tests use scripted models and do not consume subscriptions or require R:

```text
python -m pytest tests/test_agent_harness.py tests/test_workflow.py tests/test_workflow_session.py tests/test_subscription_adapters.py -q
```

Live end-to-end checks require subscription access and a working analytic R environment:

```text
python scripts/smoke_workflow.py --provider codex --confirm --exercise-harness
python scripts/smoke_workflow.py --provider claude_code --confirm --exercise-harness
```

`--confirm` approves only the bundled example's checked statistical specifications, not arbitrary model-generated plans. `--exercise-harness` enables the local statistics MCP configuration and verifies successful file/MCP calls and the requested file edit. `--rscript <path>` is available when needed. These calls consume subscription usage and write ignored run artifacts.

Windows asyncio requires local socket-pair support. The implementation tests had to run outside the restricted execution sandbox because it blocked that OS operation; it was not an application-level network dependency or a reason to disable the tests.

## 11. Constraints for further development

- **Numerical verification is scoped.** Structured engine results are schema-checked; explanation references and certain method associations are checked. Qualitative scientific interpretation is not fully verified. Arbitrary workspace documents are not validated statistical reports.
- **Tool authority is explicit.** File tools have limited mounts. Additional Python/MCP tools may have wider permissions. Add only the capabilities required for a task, and preserve the analyst approval boundary for statistical execution.
- **State is currently local and temporary.** There is no persistent graph checkpoint database, durable job queue, cross-session memory, or automatic task recovery. MCP execution caching is process-local.
- **Tool use is sequential and bounded.** One tool call is returned per model turn. Each CLI call resends the current history. There is no token-budget compaction, automatic provider fallback, or native API model selection UI.
- **The default task is analysis.** Dataset activation is controlled by the dashboard. Reading a file does not import it into the selected analysis. Autonomous source edits and a general research/design loop are not implemented.
- **External integrations need configuration.** Desktop MCP connections are not inherited. HTTP transport configuration is supported but no external authenticated service has been smoke-tested here.
- **Benchmark isolation needs review.** The benchmark directory is not in the filesystem mounts, and domain tools omit benchmark truth. Project documentation/source can still contain historical results; assess retrieval exposure before claiming a fresh held-out evaluation.

## 12. Handoff for a collaborator or AI coding agent

Begin with this report and `docs/ADR-001-architecture.md`. This report documents the verified implementation; it does not authorize a wider product scope. Historical design documents are background, not a description of the current runtime.

Then inspect `git status` and the source map before editing. Preserve any subsequent local changes, including untracked files. Do not reset the checkout or assume the pre-migration base commit reproduces this report.

Preserve these behaviors when extending the system:

1. Keep model planning and explanation separate from numerical engine computation. Add statistics through the engine/registry/schema contracts, not through unverified model text or a shell shortcut.
2. Keep the host-owned review interrupt, data identity checks, and approved-plan hash checks. MCP execution must remain bound by a trusted host to the approved inputs.
3. Reuse `PlanningToolbox`, `ExplanationToolbox`, and `run_plan`; do not create a second validator or a second statistical implementation for MCP.
4. Keep file/external tool execution in the application harness. Re-enabling CLI-native tools would create an additional tool loop outside the current trace and permission model.
5. Preserve the tested correction, duplicate-action, and explanation-regeneration behavior. Background workers should update session data; Shiny reactive updates belong on its UI thread.
6. Extend the relevant tests and documentation with a change. Report missing package/runtime coverage explicitly. Do not carry historical SDK benchmark scores forward as new-agent performance.

Suggested follow-up work, **not yet implemented or approved as the next task**:

| Candidate work | Starting point | Completion evidence |
|---|---|---|
| Evaluate the migrated agent on the request benchmark | `scripts/run_benchmark.py`, `benchmark/score.py`; review retrieval exposure first | New provider-labelled score reports and failure analysis |
| Verify the wider statistical runtime | Registry, pinned R library, engine/remote tests | Full dependency-specific numerical tests; explicit local/remote coverage |
| Add another external service | MCP config and `mcp_tools.py` | Narrow tool allowlist, authentication setup, failure tests, live integration evidence |
| Add direct API model support if requested | Model construction in `harness.py`, adapter/provider selection | Standard LangChain model integration and tool-call/approval regressions |
| Make paused tasks survive restart if required | Graph checkpointer and `WorkflowSession` | Restart/resume tests with no duplicate engine execution |
| Support agent-authored design/simulation tasks if requested | Existing simulation engine and plan contracts | A separately specified design workflow with review and numerical validation |

The next collaborator should choose a concrete task with the project owner rather than implement this entire list by default.

## 13. Changes after review (2026-11-17)

The branch was reviewed on 2026-11-16 (full Python suite on Rockfish, a live Codex run, an independent Codex review; the
report is kept outside the repository). These changes were made before it went into `main`:

| Change | Where | Why |
|---|---|---|
| The failure fixture of `test_backend_failure_yields_error_trace` reads the dataset first, then fails | `tests/test_robustness.py` | The test failed every time; it checks that a failing stage keeps its tool calls |
| Root `project_protocol.md` removed | — | A local tool's template with a local path, not project content |
| `plan.request` keeps the request verbatim, `received_at`, and each correction with its time in `corrections` | `workflow.py` | The schema defines `request.text` as verbatim; corrections were being appended to it |
| A run in which some configurations failed is explained; the failed ones are named (agent context, a dashboard note); only a run in which every configuration failed stops | `workflow.py`, `orchestrator.py`, `app.py` | Steve's decision; `explain.py` already marks failed configurations |
| A tool call whose `arguments_json` is not valid JSON goes back to the model with the reason, at most twice and within the stage's model-call budget | `adapters/chat_model.py`, `harness.py` | One escaping slip ended the whole stage |
| A failed configuration reaches the explanation by its identity and error only | `workflow.py` | A result that failed the result-schema check keeps its rejected estimates; they must not become quotable references |
| Accepted analyst corrections are passed to the explanation stage | `workflow.py` | With the request kept verbatim, a correction such as "explain in Chinese" would otherwise not reach it |
| A failed revision keeps the reviewed plan, which can still be confirmed; the correction that failed is dropped | `workflow.py`, `orchestrator.py` | The previous plan disappeared |
| Default model, reasoning effort and CLI path per provider from the environment (`DYNBORROW_CODEX_*`, `DYNBORROW_CLAUDE_*`); the Codex CLI inside the macOS ChatGPT app is found without PATH | `adapters/subscription_cli.py`, `.env.example` | Model and effort could not be pinned; a CLI outside PATH could not be used |
| `plan.agent.model` records the model that answered when the CLI reports it (Claude Code), `plan.agent.effort` the requested effort; prompt version planning-v0.9 | `workflow.py`, `plan.schema.json`, `tools.py` | "CLI default" said nothing about the model; new runs are not comparable with the SDK-era benchmark rounds |
| The Plan page shows who confirmed the plan, when, and its hash | `app.py` | Makes the confirmation rule visible |
| `smoke_explain.py` again runs the example plan and explains it, with `--no-explain`, `--all-configs`, `--out` and `--backend` | `scripts/smoke_explain.py` | Those modes are how runs made on Rockfish get explained on a machine with a login |
| `matches_example` moved into `workflow.py` | `workflow.py`, tests, script | `tests/test_workflow.py` failed to import when run alone |
| CI installs the locked versions (`uv sync --locked`) | `.github/workflows/ci.yml` | `langchain.mcp` is a beta interface; an unpinned install can break CI |
| The design docs state the execution rule: nothing runs without analyst confirmation | `docs/design/AGENT_DESIGN*.md` | Steve's decision of 2026-11-17, which follows this design |

Left as they are: `load_run` still refuses a saved run whose participant CSV path was not a bare file name (the runner
renames it, and the data hash includes the path); MCP stdio servers get the MCP SDK's minimal environment, so pass `env`
in the configuration when a server needs `DYNBORROW_*` settings; at most three explanation submissions.

## 14. Starting draft and upload template (2026-11-18)

| Change | Where | Why |
|---|---|---|
| The planning agent receives a starting draft built by code: the anchors and every method that can run on the dataset, with register defaults or the platform's example values (`screening.comparison_plan`); it keeps what the request asks for and drops the rest; example values the analyst must choose still go to `missing_specifications` (rule 3); the draft carries no decision rule (the agent writes it from the request, rule 9); prompt planning-v0.11; benchmark 43/43 on the pushed code (L3 in `docs/EVALUATION.md`) | `workflow.py` (`draft`), `prompts/planning_system.md`, `tools.py` | Method recommendation is code (Steve, 2026-11-18); the agent no longer starts from a blank plan |
| The Plan page's "Use the example plan" button is gone; `plans.example_plan` stays (tests, scripts and the compare-all screening build on it) | `app/app.py` | Redundant once the agent starts from the recommended plan |
| Upload from one CSV table in a fixed layout, checked with row and column and converted to the platform dataset; template download filled with an example | `ingest.py`, `app/app.py` (Data page), `docs/DATA_TEMPLATE.md` | Users upload in a prescribed format instead of writing the dataset JSON (Steve, 2026-11-18); no agent reads the data |
