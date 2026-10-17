# ADR-001: Architecture of the dynamic borrowing dashboard

Date: 2026-10-17. Status: accepted for the kickoff version.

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
3. **The agent produces a plan, not numbers.** The planning agent has read-only tools (validate dataset, list compatible
   methods, read method documentation, draft/validate plan). It must finish by calling `submit_plan` with a plan that
   validates against `plan.schema.json`. Execution is a deterministic Python function that refuses to run unless
   `plan.status == "confirmed"` and the dataset hash matches.
4. **Two LLM backends behind one interface.** `ClaudeSDKBackend` (Claude Agent SDK, Opus 5.5, uses the developer's Claude
   Code subscription login; used for development and benchmark runs) and `GeminiBackend` (google-genai; the end-user default).
   Both see the same system prompt, tool definitions and plan schema; the orchestrator and gates are identical.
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
