# Borrowing Studio

Software for **borrowing historical or external control data** in a two-arm trial. It is written for statisticians in
drug development who are weighing whether, and how much, to borrow external controls.

You give it one current trial, with treatment and control arms, and one or more historical or external control arms. It
then does four things:

- checks the data;
- suggests the borrowing methods that apply;
- runs each method with the original authors' R packages or code wherever they exist;
- puts the results side by side on the same scale, with what each method borrowed and why.

The endpoint can be binary, continuous, or time to event.

Every number on screen comes from a statistical engine. A language-model assistant can draft the analysis plan and
explain the differences between methods. It never produces numbers, and nothing runs until an analyst approves the plan.

## What a session looks like

1. **Data.** Upload one CSV table in the template layout, or a dataset JSON:
   - binary and continuous endpoints: one row per arm (summary counts or means);
   - time to event, or covariates: one row per patient.

   The check reports every problem with its row and column and does not guess. The layout is described in
   [`docs/DATA_TEMPLATE.md`](docs/DATA_TEMPLATE.md). If baseline covariates are present, Studio compares the current and
   external populations and asks whether to use covariate-adjusted methods, unadjusted methods, or both.
2. **Methods.** Studio lists every method that can run on these data, marks the suggested ones, and adds two benchmarks:
   no borrowing, and full pooling. Each method has a page that says:
   - what it assumes;
   - which settings matter;
   - what a given value means for these data;
   - what the method does not cover.

   You can set one value or several. With "try several settings" a method runs over a grid of up to two settings in
   the same run.
3. **Plan.** Studio drafts the exact plan that will run: estimand, decision rule, covariates, every setting of every
   method. The analyst approves it under their name. Missing settings block the run; nothing is filled in silently.
4. **Results.** For each method, Studio shows:
   - the treatment effect, with its interval;
   - the hypothesis test: reject or do not reject H₀, with P(effect > 0 | data) for Bayesian methods and a one-sided
     p-value for frequentist ones;
   - the control-arm estimate;
   - how much was borrowed: weight, and prior effective sample size where the method defines one;
   - the checks that need a look: MCMC diagnostics, covariate balance, conflict between current and external controls.
5. **Export.** You can download:
   - the results as CSV;
   - an R script that reruns the analysis;
   - an analysis package with the data, the approved plan, every engine input and output, package versions, seeds and
     file hashes.

## Methods

Status as recorded in the method register ([`src/dynborrow/register/methods.yaml`](src/dynborrow/register/methods.yaml)).
Only methods marked `ready` run in Studio.

What each method fits, which data it needs, how the methods are classified, and a link to the code of each one (in
Chinese): [`docs/MINIMUM_SET.md`](docs/MINIMUM_SET.md).

| Method | Binary | Continuous | Time to event | Engine |
|---|:-:|:-:|:-:|---|
| No borrowing / full pooling (benchmarks) | ✓ | ✓ | ✓ | hdbayes; closed form |
| Power prior, fixed a0 | ✓ | ✓ | ✓ | hdbayes, BayesPPD; closed form |
| Normalized power prior | ✓ | ✓ | ✓ | hdbayes, BayesPPD, NPP; quadrature |
| Robust MAP prior | ✓ | ✓ | | RBesT; hdbayes |
| Empirical-Bayes robust MAP | ✓ | ✓ | | authors' code (EBrmap) with RBesT |
| BHM / EXNEX, piecewise exponential | | | ✓ | authors' code (JAGS) |
| Commensurate prior | ✓ | ✓ | ✓ | psborrow2; own Stan model |
| Latent exchangeability prior (LEAP) | ✓ | ✓ | | hdbayes |
| Self-adapting mixture prior (SAM) | ✓ | ✓ | ✓ | SAMprior |
| Bayesian discount prior | ✓ | ✓ | ✓ | bayesDP; closed form |
| Elastic prior (step function) | ✓ | ✓ | | the paper's formulas |
| Test-then-pool | ✓ | ✓ | | closed form |
| Propensity-score power prior | ✓ | ✓ | | psrwe |
| Propensity-score composite likelihood (PSCL) | ✓ | ✓ | | psrwe |
| Propensity-score SAM | ✓ | ✓ | | SAMprior |
| Propensity-score commensurate prior | ✓ | | ✓ | psborrow2 |
| Propensity-score-stratified Kaplan–Meier | | | ✓ | psrwe |
| Selective borrowing (srEC) | | ✓ | ✓ | SelectiveIntegrative |
| Tan two-step hybrid control | | | ✓ | authors' code |
| Case-weighted power prior | | ✓ | ✓ | authors' code (survival); RWD_lang project code (continuous) |

A covariate-adjusted regression with g-computation (binary, continuous) is in the register as a benchmark reference
for method comparisons; it is not offered in Studio.

The following methods are in the register but do not run in Studio yet:

| Method | Status |
|---|---|
| Empirical-Bayes power prior | validation pending |
| Calibrated power prior | implementation needed |
| EXNEX for binary data | deferred |
| Multisource exchangeability model | deferred |

Estimands:

| Endpoint | Treatment effect | Control-arm estimate |
|---|---|---|
| Binary | risk difference | control response rate |
| Continuous | mean difference | control mean |
| Time to event | RMST difference at a horizon t\* fixed in the plan (the same t\* for every method) | control RMST and survival at t\* |

For time to event, a marginal log hazard ratio is also available on request.

## How each method was checked

Each method has a folder under [`codebase/methods/`](codebase/methods/) with:

- the authors' code or package snapshot;
- the runs that reproduce the original paper's tables or figures;
- a `status.json` with the verdict.

Engine tests in `engines/tests/` compare each engine with a closed form or an independent implementation where one
exists. The current status of every method, per endpoint, is on the
[`status` branch](https://github.com/SteveGaoQX/borrowing-dashboard/blob/status/STATUS.md).

Where our implementation departs from the paper or the package, the method's register entry says so under
`support_boundaries`, and Studio shows it on the method's page.

## Running it

```bash
# Python environment (uv)
uv sync --locked --extra dev
# R engines: renv restores the pinned library
Rscript -e 'setwd("engines"); renv::restore()'
# Studio
.venv/bin/shiny run --port 8766 --app-dir src dynborrow.app.studio:app
```

**Requirements and settings.**
- hdbayes and psborrow2 need CmdStan (`cmdstanr::install_cmdstan()`).
- The survival EXNEX engine needs JAGS.
- Copy `.env.example` to `.env`.
- Set `DYNBORROW_RSCRIPT` if R is not on `PATH`.

**Assistant.** It is optional. It uses a signed-in Codex or Claude Code command-line client (`codex login`,
`claude auth login`). API keys are never used as a fallback.

**Slurm cluster.** Methods that take minutes can run on a cluster instead of locally. See
[`skipjack/README.md`](skipjack/README.md) and the `DYNBORROW_DEFAULT_SITE` settings in `.env.example`.

**Tests:**

```bash
.venv/bin/pytest -q
Rscript -e 'setwd("engines"); testthat::test_local()'
```

**Other ways in.**
- A local MCP server (`python -m dynborrow.mcp.server`) exposes the method register and plan validation to other
  agents.
- `dynborrow.agent.workflow` runs the same plan → approve → run → explain cycle as a LangGraph graph.

## Repository layout

```
engines/            R package borrowengines: one engine per method, renv.lock, engine tests
src/dynborrow/      Python package
  register/         method register (methods.yaml): models, settings, defaults, references, support boundaries
  engine/           plan checks, runner, provenance, local and cluster execution
  app/              Studio (studio.py) and its result panels
  agent/            plan drafting and result explanation (LangGraph); numbers in explanations are checked against engine output
  schemas/          dataset and plan JSON schemas
codebase/methods/   per-method validation folders (authors' code, reproduction runs, status)
examples/           example datasets and demo runs
benchmark/          analyst requests with expected plans, for evaluating the planning assistant
docs/               design notes (docs/design/), data template, architecture decisions
skipjack/, rockfish/  Slurm job scripts
```

## Contributors

- **Qiuxin (Steve) Gao.** Project lead: design, method register, R engines and Studio. Reviews and merges every change.
- **Sijia Zhu.** Compare-all mode: covariate screening and the cross-method comparison table. Validation of the
  propensity-score and selective-borrowing methods: PSCL, PS-SAM, PS-stratified Kaplan–Meier, PS commensurate prior,
  srEC, and MEM with BART.
- **Zhenyu Tan.** Survival engines: normalized power prior and empirical-Bayes power prior. The first survival
  commensurate model, the elastic prior and its hyperparameter review, and the case-weighted power prior's censoring and
  RMST fixes.
- **Jiayue.** Validation of BHM/EXNEX, LEAP, EB-rMAP for survival, and the discount prior on piecewise exponential
  survival. The closed-form continuous empirical-Bayes power prior engine, and the review of the planning benchmark.
- **Yao Zhao.** The LangChain/LangGraph agent backend.
- **Advisor:** Yanxun Xu, Johns Hopkins University.

## Status

This is research software under active development. Results are as good as the methods' assumptions and the data. The
software has not been validated for regulatory submissions. Please report problems through GitHub issues. Changes go through pull requests; see [`CONTRIBUTING.md`](CONTRIBUTING.md).
