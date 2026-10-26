# ADR-002: Remote execution of heavy engines on Rockfish

Date: 2026-10-18. Status: accepted; environment being built (see `rockfish/`).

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

## Answers from the 2026-10-18 survey

1. **Access**: `ssh rockfish` (alias in `~/.ssh/config`, user qgao13, key installed 2026-10-18; no jump host). Login node runs Rocky Linux 8.8.
2. **R**: the shared conda environment `/home/qgao13/.conda/envs/RWD_survival` provides R 4.4.1 (RBesT 1.8.2, SAMprior 2.0.0, psrwe 3.2, rstan 2.32.7, cmdstanr 0.9.0.9000 installed there; CmdStan itself **not** installed; hdbayes / psborrow2 absent). We use that R but a **separate renv library** for the project (`engines/renv/library` under the cluster checkout) so the shared environment stays untouched; versions therefore match the laptop's lockfile (RBesT 1.12.0 etc.) except R itself (4.4.1 vs 4.5.1, recorded in provenance). Compilers: conda g++ and system gcc 9.3 — enough to build CmdStan.
3. **Slurm**: account `yxu70`, qos `normal`; partitions `shared` (64 cores / 256 GB per node, 36 h limit; ~580 jobs queued at survey time), `express` (8 h, 128-core nodes), `parallel` (3 d), `bigmem`. Account `yxu70_gpu` exists for GPU partitions (not needed).
4. **Storage**: the group's `/data/yxu70` quota was full on 2026-10-18 (writes fail), so code, renv library, CmdStan and job folders all live under `/scratch4/yxu70/qgao13/` (`borrowing-dashboard/`, `cmdstan/`, `borrowing-jobs/`). Scratch may be purged (about every three months, Steve 2026-10-26); everything there is rebuildable from the repository plus `setup_env.slurm`. Group-readable: Lang Lang (`llang7`) is in the same group.

## Implementation (in progress)

- `rockfish/setup_env.slurm`: one-off build job (renv restore from PPM rhel8 binaries with CRAN fallback, CmdStan install, hdbayes + psborrow2, test suite).
- `rockfish/run_envelope.slurm`: one envelope per job; writes `result.json`, `job.json` (job id, node), logs and exit code into the job folder.
- `rockfish/sync.sh`: rsync of the working tree to the cluster checkout. *Retired 2026-10-26: the cluster checkout became the
  only working copy (edits, tests and commits happen there and it pushes to GitHub); see `rockfish/README.md`.*
- Python side (next): `dynborrow.engine.remote` — `RockfishRunner.run_one(envelope, dataset)` = rsync job folder → `sbatch --export=ALL,JOB_DIR=…` → poll `squeue`/`exit_code` → fetch `result.json` → schema validation → provenance `executed_on = "rockfish"`, `slurm_job_id`, `node`, remote package versions. Register engines gain `site`.
