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
- `sync.sh` — rsync the working tree to the cluster (excludes virtualenvs, libraries, run outputs).

Slurm: account `yxu70`, partition `shared` (qos `normal`, 64-core 256 GB nodes, 36 h limit); `express` (8 h, 128-core
nodes) for short jobs; `parallel` (3 d) for big grids.
