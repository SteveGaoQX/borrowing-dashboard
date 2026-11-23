# Handoff — how to pick this project up in a fresh session (local or cloud)

Repository: https://github.com/SteveGaoQX/borrowing-dashboard (private). Kickoff deck: https://claude.ai/artifact/JnyBcXMCqD1WjDuNjNaP8z (private; export PPTX/PDF from Share).
Brief: `docs/brief/`. Decisions: `docs/ADR-001-architecture.md`. Status: `docs/STATUS.md`. Full task list with owners: `docs/TASKS.md`.

**Start with the [15 November 2026 agent framework update](updates/2026-11-15-agent-framework-update.md)** for the current project scope, LangChain/LangGraph design, MCP interfaces, verification, and AI collaborator handoff. Platform notes below retain their original machine context. The final kickoff checklist is historical, not the current development queue.

## 1. First ten minutes

```bash
bash scripts/bootstrap_cloud.sh            # what this machine can run: Python, R, compilers, CRAN/PyPI/LLM endpoints, credentials present?
bash scripts/bootstrap_cloud.sh --setup-python   # create .venv with uv and install the package
bash scripts/bootstrap_cloud.sh --restore-r      # restore the pinned R library (compiles rstan on Linux: 20–40 min)
bash scripts/bootstrap_cloud.sh --test           # pytest + testthat (needs both of the above)
```

What runs where:

| Work | Needs | Cloud session | Local Mac | Rockfish |
|---|---|---|---|---|
| schemas, register, orchestrator, agent code, benchmark scorer, docs, slides | Python only | yes | yes | – |
| R engines, numerical validation, OC simulation | R 4.3+ with renv library (rstan compiled) | only if `--restore-r` succeeds | yes (library already restored) | yes for big grids |
| live agent runs (Codex / Claude Code) | corresponding CLI with subscription login | only with that CLI and user login available | yes | only with explicit runtime/login setup |
| dashboard click-through | a browser on the same machine | no port preview | yes | no |

Never commit secrets. Locally, keys live in `.env` (gitignored); in the cloud, in the environment's secrets.

**Execution site.** `DYNBORROW_DEFAULT_SITE=rockfish` in the Mac's `.env` sends every engine run to Rockfish (decision 2026-10-18: no R compilation on the laptop). The test-suite forces `local`; CI runs local on Linux. `DYNBORROW_FORCE_SITE` overrides everything for one process.

**Teammates / other machines.** Copy `.env.example` to `.env`. Without `DYNBORROW_DEFAULT_SITE` everything runs locally; the job scripts in `rockfish/` work for any member of group yxu70 from their own clone (`rockfish/README.md`, section Teammates); the remote runner's defaults are Steve's paths, override them with `DYNBORROW_ROCKFISH_*` in `.env`. On a machine without Rockfish access the Stan engines (COMMENSURATE) either need `DYNBORROW_LOCAL_STAN=1` with an R toolchain that compiles Stan, or they fail at execution with an ssh error (task 5b.5). Every other ready method runs locally once `renv::restore()` has finished (CI on Ubuntu does exactly this).

## 2. Commands

```bash
# tests
.venv/bin/pytest -q tests
( cd engines && Rscript -e 'testthat::test_dir("tests/testthat")' )
# deterministic demo on the three example datasets (writes examples/runs/, docs/figures/)
.venv/bin/python scripts/demo_run.py
# operating characteristics: 500 reps, rMAP 100, history shifts 0 and +0.20 (args: reps rmap_reps shifts seed)
.venv/bin/python scripts/run_oc_demo.py 500 100 0,0.20 7 && .venv/bin/python scripts/oc_figure.py
# live agent smoke test and benchmark
.venv/bin/python scripts/smoke_agent.py --provider codex
.venv/bin/python scripts/run_benchmark.py --provider claude_code      # results under benchmark/runs/<timestamp>-claude_code/
# dashboard
.venv/bin/shiny run --port 8766 dynborrow.app.app:app   # 8765 is taken by another local service on this Mac
# CLI
.venv/bin/dynborrow methods | validate-dataset <json> | run <plan.json> <dataset.json>
```

## 3. Conventions that must hold

- **Engines compute, the agent plans, the analyst confirms.** No LLM output ever becomes a number in a result.
- **Register statuses change only with validation evidence** written under `validation_evidence` (see `src/dynborrow/register/methods.yaml`, changelog at the top).
- **Contracts**: `src/dynborrow/schemas/*.json`. A new engine returns the result schema with `basis`, interval `type`, `weight.definition`, `prior_ess[].definition` filled in. Different formulations are different register entries.
- **Provenance**: Python computes `data_hash` / `config_hash` (canonical JSON, sorted keys); R echoes them. Seeds come from `plan.execution.seed`.
- **Gates** live in `src/dynborrow/engine/runner.py::gate_plan`; do not bypass them for convenience. `allow_pending=True` is development only and is recorded in the run record.
- Treatment arm prior Beta(1,1) in every configuration (ADR-001 §6).
- Commit messages end with the co-author line used so far; keep `renv.lock` and `pyproject.toml` in sync with what you install.

## 4. Known gotchas

1. **renv library path.** The R project is also an R *package*, so renv would relocate the library to `~/Library/Caches` (macOS) or `~/.cache` (Linux). `.Rprofile`, `exec/run.R`, `exec/simulate.R` and the test helper pin `RENV_PATHS_LIBRARY` to `engines/renv/library`. Keep that when adding scripts.
2. **BayesPPD random a0** uses one independent a0 per historical study; the quadrature reference uses a common a0. They agree only with one historical study; results label the formulation.
3. **One-sided rule and history direction.** Type I error inflation from pooling shows when historical controls are *lower* than the current control (shift −0.20). With history *higher*, rejection rates drop toward 0 instead.
4. **Subscription login expires.** Sign in again with `codex login` or `claude auth login` as the account running the dashboard. The adapters require subscription authentication and never fall back to API billing. The desktop-app session can look healthy while the CLI login is expired.
5. **Shiny reactive effects**: never read and set the same `reactive.Value` inside one effect (self-triggering loop); use `with reactive.isolate()` (see `bump()` in `app.py`). Plotly HTML injected via `render.ui` does not execute; plots are server-rendered PNGs.
6. **psrwe has no unit tests**; validate degenerate cases (`total_borrow = 0`, single stratum) before calling PSCL ready.
7. **SAMprior `summary(mix)`** emits a quantile-precision warning on tiny samples; the SAM engine computes the mixture mean directly instead.
8. **This Mac cannot compile Stan programs**: `~/.R/Makevars` points at Homebrew LLVM with a missing SDK (`MacOSX26.sdk`), so `rstan::stan_model()` fails at link time (`ld: library not found for -lSystem`, TBB symbol errors). Precompiled packages (RBesT) are unaffected. The commensurate engine therefore runs on Rockfish from the Mac (`site: local_if_stan`); on Linux/CI/Rockfish set `DYNBORROW_LOCAL_STAN=1` to run it locally.
9. The benchmark runner buffers stdout; per-request JSON files appear in `benchmark/runs/<ts>-<backend>/` as they finish.
10. **renv sandbox on the cluster.** With the default `RENV_CONFIG_SANDBOX_ENABLED=TRUE`, each R start-up on Rockfish rebuilt renv's sandbox library on /scratch4; under concurrent jobs this took minutes per process ("renv took longer than expected (98 seconds) to activate the sandbox"). `rockfish/env.sh` disables it; do not re-enable. The same file caps BLAS/OpenMP/TBB threads at the job's CPUs.
11. **Shiny pollers must not read the value they bump.** An effect that reads `tick()` and then sets `tick` re-runs inside the same flush forever (1000 times in 60 ms in a test) and the browser never receives another update: the page goes blank or grey while the server looks idle. The pollers depend on `kick` (set once when a job starts) and re-schedule themselves with `reactive.invalidate_later`.
12. **Plotly is rendered as inline HTML**, with plotly.js served from `src/dynborrow/app/www/`, not through shinywidgets: the anywidget comm layer produced `Syncing error: no comm channel defined` whenever a widget output was re-rendered or removed, and the result outputs are created only after a run exists (`results_body`), so nothing spins while engines work.

## 5. Historical kickoff checklist

1. Fix the two annotation/scorer issues from benchmark round 1 (`benchmark/score.py`: match params against *any* configuration of a method; V05 should accept a missing-spec question about the decision probability; X02 should accept a missing-spec/review question instead of requiring the anchor), then re-score the saved plans without re-running the agent.
2. Add teammates as collaborators; agree the A/B/C split (slide 11, `docs/TASKS.md`).
3. PSCL route (tasks 2.7–2.10) with a synthetic participant-level generator.
4. OC suite at ≥1000 replicates over the scenario grid (task 3.4); run large grids on Rockfish.
5. Held-out benchmark + robustness tests (tasks 4.7–4.8); use the Codex or Claude Code adapter.
6. Dashboard: sensitivity controls with invalidation (5.6); audit report export (5.5).
