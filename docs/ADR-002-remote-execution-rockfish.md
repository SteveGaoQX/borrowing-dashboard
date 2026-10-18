# ADR-002: Remote execution of heavy engines on Rockfish

Date: 2026-10-18. Status: proposed (design only; implementation after the open questions are answered).

## Context

Three catalogue methods (commensurate prior via hdbayes/psborrow2, LEAP, PS-commensurate) and any large simulation grid
need CmdStan or hours of CPU. CmdStan is a heavy install (C++ toolchain, compiled Stan models) that we do not want in
every developer environment or in CI, and the laptop should not run thousand-replicate grids. Qiuxin has a working
environment on the JHU Rockfish cluster (used for earlier StatsBench runs).

## Decision (proposed)

Add an **execution site** to the engine contract and a **remote runner** that executes an envelope on Rockfish through
the existing JSON files; results come back in the same result schema with extra provenance.

- Register: each engine entry gains `site: local | rockfish` (default local). Methods whose only engine is remote stay
  `ready` only if the remote validation evidence exists.
- Orchestrator: `run_one()` dispatches on the engine's site. The local path is unchanged. The remote path:
  1. writes `envelope.json` + `dataset.json` into a per-run folder under a shared scratch path on Rockfish (`rsync`/`scp` over SSH);
  2. submits one Slurm job (`sbatch`) that runs `Rscript exec/run.R --envelope … --data … --out …` with the Rockfish renv
     library (CmdStan installed once under the user's home via `cmdstanr::install_cmdstan()`);
  3. polls for `result.json` (or the job state) with a time limit; copies it back; validates against the result schema;
  4. records `provenance.executed_on = "rockfish"`, the Slurm job id, node, and the remote package versions.
- Simulations: `exec/simulate.R` and `exec/simulate_pscl.R` already run in-process; on Rockfish they become array jobs
  (one scenario per task) writing `*.oc.json` back to the shared folder; `scripts/oc_figure.py` reads the folder as today.
- Dashboard: a remote configuration shows a "queued on Rockfish" state and a refresh button instead of blocking; results
  carry a visible "computed remotely" badge with the job id.

## Why a job per call and not a resident listener

A process that stays up to receive inputs is the natural idea, but on a shared HPC system it has to live inside a Slurm
allocation (login nodes are not for resident services), and allocations have wall-clock limits, so the "listener" would
have to be resubmitted and the client would need to find it. A job per envelope (or per simulation scenario) uses only
what Slurm offers, survives restarts, and leaves a job record per result, which is better provenance anyway. If queue
latency turns out to be a problem for interactive use, a middle ground is one long interactive allocation that watches
the shared folder (a file-queue worker) and is resubmitted by cron; the client code is the same either way.

## Consequences

- Interactive latency for remote methods is minutes (queue + R start-up + sampling), so they are run as explicit
  "submit and come back" jobs, never from a slider.
- Reproducibility needs the Rockfish side pinned too: the same `renv.lock` restored there, plus the CmdStan version in provenance.
- Secrets are not involved; SSH access is the developer's own.

## Open questions (needed before implementing)

1. SSH alias / hostname and whether non-interactive SSH (keys) works from the laptop; is there a jump host?
2. Is R ≥ 4.3 available on Rockfish (module name?) and is CmdStan already installed in the user's home?
3. Slurm account and partition to use; typical queue wait; wall-clock limit per job.
4. A shared scratch path for the job folders (e.g. under `/scratch4/<pi>/`), and its retention policy.
