# ADR-001: Architecture of the dynamic borrowing dashboard

Date: 2026-10-17. Agent execution updated 2026-11-15 for the subscription workflow.

## Decisions

1. **Two runtimes, one contract.** R holds every statistical engine (the borrowing packages are R packages and the brief
   names RBesT, BayesPPD, SAMprior, psrwe as candidate engines). Python holds the orchestrator, agent, dashboard and
   provenance store. They communicate only through JSON files that validate against `src/dynborrow/schemas/*.json`:
   one *configuration* (method + parameters + estimand + MC settings) and one *dataset* in, one *result* out.
   Rationale: the R side can be tested on its own with testthat; the Python side never parses R objects; a teammate can
   add a method by writing one R adapter plus one register entry.
2. **Reference implementations next to package engines.** For the binary endpoint the fixed power prior is conjugate
   (closed-form Beta) and the normalized power prior reduces to a one-dimensional integral over `a0`, which we evaluate by
   quadrature. These reference engines are the oracle of the numerical validation suite; package engines (BayesPPD, NPP,
   RBesT, SAMprior) are compared against them with prespecified tolerances.
3. **The agent produces a plan, not numbers.** LangChain `create_agent` owns model/tool loops for planning and explanation.
   `SubscriptionChatModel` implements `BaseChatModel.bind_tools` over the subscription CLIs; the CLIs return structured
   tool decisions and their native tools remain disabled. Agents choose statistical tools, inspect source/docs, create
   and edit task workspace files, and call explicitly configured MCP tools. The planning agent calls `submit_plan` with a plan that
   validates against `plan.schema.json`. Execution is a deterministic Python function that refuses to run unless
   `plan.status == "confirmed"` and the dataset hash matches.
   LangGraph still owns analyst review and checks the approved plan hash before dispatch. The standalone
   `dynborrow.mcp.server` exposes registry discovery and validation; an explicitly host-bound confirmed plan enables
   `run_approved_analysis`, using the same runner. No model-facing tool accepts an arbitrary approval.
4. **LangGraph owns the task chain.** Codex and Claude Code CLI adapters use subscription authentication
   and structured responses with native tools disabled. LangChain agents call the registered tools;
   the outer graph pauses for analyst confirmation bound to the plan hash, executes through the existing
   runner, and generate/verify explanation references. `WorkflowSession` runs the graph in background
   workers and publishes results before explanation completes. Validation retries are bounded and
   checkpoints are in memory. The previous Claude SDK and Gemini paths are retired.
5. **Dashboard in Shiny for Python.** Same reactive model as R Shiny (familiar to the team), one Python process for UI,
   agent and orchestration; R is invoked per engine call.
6. **Treatment-arm convention.** Borrowing concerns the control arm only. The treatment arm uses the same vague
   Beta(1,1) prior in every configuration, so differences between configurations are attributable to the control prior.
   The convention is part of the plan (`estimand.treatment_prior`) and is printed on every comparison view.

## Consequences

- Per-call R start-up (~2-5 s) is acceptable for the kickoff version; a persistent R worker is a later optimisation.
- Covariate-aware methods (psrwe PS composite likelihood) need participant-level data; the dataset schema carries an
  optional `participant_level` block, and the register marks the route `implementation_needed` until its adapter and
  diagnostics exist.
