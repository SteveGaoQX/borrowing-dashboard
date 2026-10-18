# Rockfish (JHU ARCH) execution

Project checkout on the cluster: `/scratch4/yxu70/qgao13/borrowing-dashboard` (the group's `/data/yxu70` quota was full on
2026-10-18, so everything lives on scratch4; the renv library and CmdStan can be rebuilt with `setup_env.slurm` if scratch is purged).
Synced from the laptop with `rockfish/sync.sh`. Job folders: `/scratch4/yxu70/qgao13/borrowing-jobs/<run_id>/`.
R comes from the shared conda environment `RWD_survival` (R 4.4.1); the project keeps its **own** renv library under
`engines/renv/library` so the shared environment is never modified. CmdStan is installed once under `/scratch4/yxu70/qgao13/cmdstan`.

- `setup_env.slurm` — one-off: restore the renv library (PPM rhel8 binaries, CRAN fallback), install CmdStan, add
  cmdstanr / hdbayes / psborrow2 to the project library, run the engine test suite. Submit from the checkout:
  `sbatch rockfish/setup_env.slurm`.
- `run_envelope.slurm` — runs one configuration envelope through `engines/exec/run.R` (used by the remote runner).
- `run_tests.slurm` — engine self-test + the full testthat suite with Stan enabled (rstan compiles on the node, psborrow2 runs
  through CmdStan). `sbatch rockfish/run_tests.slurm`; one file only: `sbatch --export=ALL,FILTER=commensurate rockfish/run_tests.slurm`.
  This is the authoritative run of the Stan-dependent tests: the laptop skips them (`DYNBORROW_LOCAL_STAN` unset) and CI has no CmdStan.
- `sync.sh` — copy the working tree to the cluster (tar over ssh; excludes virtualenvs, libraries, run outputs).
- `backup.sh` / `backup.slurm` — Time-Machine-style daily snapshots of `/scratch4/yxu70/qgao13` into `~/backups/scratch4-qgao13/<stamp>/`
  (hard-linked against the previous snapshot, 14 kept, `latest` symlink). The Slurm job re-submits itself every 24 h; `scancel -n bd_backup` stops it.
  Run `bash rockfish/backup.sh` by hand for an immediate snapshot.

Status 2026-10-18: `setup_env.slurm` (job 32153274, 15 min, 6 GB peak) restored the full library — same versions as the laptop
lockfile (RBesT 1.12.0, BayesPPD 1.1.3, NPP 0.7.0, SAMprior 3.0.0, psrwe 3.2.2, rstan 2.32.7) plus cmdstanr 0.9.0, hdbayes 0.2.0,
psborrow2 0.0.5.1 and CmdStan 2.40.0. `scripts/smoke_remote.py` ran NO_BORROW / PP_FIXED / RMAP end to end from the laptop
(run `20261018T110435-a2e1ff`, 3/3 ok, 89 s wall including queueing, ~7 s engine time each, provenance `executed_on=rockfish`).
Usage: the project area is 1.5 GB of `/scratch4` (filesystem 81 % full, 389 TB free; no per-user quota shown); snapshots in home
are ~22 MB because rebuildable bulk is excluded.

Slurm: account `yxu70`, partition `shared` (qos `normal`, 64-core 256 GB nodes, 36 h limit); `express` (8 h, 128-core
nodes) for short jobs; `parallel` (3 d) for big grids.
