# Rockfish (JHU ARCH) execution

Project checkout on the cluster: `/scratch4/yxu70/qgao13/borrowing-dashboard` (the group's `/data/yxu70` quota was full on
2026-10-18, so everything lives on scratch4; the renv library and CmdStan can be rebuilt with `setup_env.slurm` if scratch is purged).
Synced from the laptop with `rockfish/sync.sh`. Job folders: `/scratch4/yxu70/qgao13/borrowing-jobs/<run_id>/`.
R comes from the shared conda environment `RWD_survival` (R 4.4.1); the project keeps its **own** renv library under
`engines/renv/library` so the shared environment is never modified. CmdStan is installed once under `/scratch4/yxu70/qgao13/cmdstan`.

- `env.sh` — shared environment, sourced by every job script: project = the checkout you submit from, scratch area =
  `/scratch4/yxu70/$USER`, R = the personal conda env `RWD_survival` when the user has one (Steve) else the cluster module
  `R/4.4.1-gfbf-2023b` (`DYNBORROW_R=conda|module` overrides), CmdStan = own install or the group-readable one under `qgao13`.
- `setup_env.slurm` — one-off: restore the renv library (CRAN first, PPM fallback), install or locate CmdStan, add
  cmdstanr / hdbayes / psborrow2 to the project library, run the engine test suite. Submit from the checkout root:
  `sbatch rockfish/setup_env.slurm`.
- `run_envelope.slurm` — runs one configuration envelope through `engines/exec/run.R` (used by the remote runner).
- `run_tests.slurm` — engine self-test + the full testthat suite with Stan enabled (rstan compiles on the node, psborrow2 runs
  through CmdStan). `sbatch rockfish/run_tests.slurm`; one file only: `sbatch --export=ALL,FILTER=commensurate rockfish/run_tests.slurm`.
  This is where the Stan-dependent tests run today: the laptop skips them (`DYNBORROW_LOCAL_STAN` unset) and CI has no CmdStan; any computer with CmdStan can run them too.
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

## Teammates (anyone in group yxu70)

Each person works from their **own clone** under their own scratch directory; the clone is updated with `git pull`, never edited in
place (code changes go through GitHub, where CI runs). Steve's checkout `/scratch4/yxu70/qgao13/borrowing-dashboard` is a tar
mirror of his laptop working tree: group-readable, not writable, and overwritten by his next sync, so do not work in it.

```bash
# on Rockfish, once
mkdir -p /scratch4/yxu70/$USER && cd /scratch4/yxu70/$USER
git clone git@github.com:SteveGaoQX/borrowing-dashboard.git && cd borrowing-dashboard
sbatch rockfish/setup_env.slurm        # 15-25 min: own renv library with the cluster's R 4.4.1 module; reuses the group CmdStan
sbatch rockfish/run_tests.slurm        # expect "TESTS: ... 0 failed, 0 errors"
# later
git pull && sbatch rockfish/run_tests.slurm
```

On the laptop, `.env` points the remote runner at that clone (see `.env.example`): `DYNBORROW_DEFAULT_SITE=rockfish`,
`DYNBORROW_ROCKFISH_HOST=<your ssh alias>`, `DYNBORROW_ROCKFISH_PROJECT=/scratch4/yxu70/<user>/borrowing-dashboard`,
`DYNBORROW_ROCKFISH_JOBS=/scratch4/yxu70/<user>/borrowing-jobs`. The dashboard itself runs on each laptop; it is not hosted.
Backups (`backup.slurm`) snapshot `/scratch4/yxu70/$USER` into that user's own home directory.

**No yxu70 account?** Ask Prof. Xu to add you to the `yxu70` allocation (PI action in the ARCH portal). Until then everything
except the R engines runs on the laptop, the non-Stan engines run locally after `renv::restore()`, and CI runs the whole suite
(including Stan) on every push. If you have a Rockfish account under another PI, the scripts work unchanged: submit with
`SBATCH_ACCOUNT=<that allocation>` (sbatch's environment variables override the `#SBATCH --account` line) and
`DYNBORROW_SCRATCH=/scratch4/<that allocation>/$USER`; `setup_env.slurm` then installs CmdStan into your own scratch (about 10 extra
minutes) because `/scratch4/yxu70` is not readable from outside the group. On the laptop add `DYNBORROW_ROCKFISH_SBATCH="--account=<that allocation>"`.

Verified 2026-10-18 exactly this way (clean directory, module R, empty cache, shared CmdStan): job 32158332, 46 min including the
full test suite, 543 passed / 0 failed; the reference copy is kept at `/scratch4/yxu70/qgao13/teammate-sim/borrowing-dashboard`.

Two cluster-specific settings in `env.sh` matter for throughput: **renv's sandbox is disabled** (`RENV_CONFIG_SANDBOX_ENABLED=FALSE`;
with it on, every R start-up rebuilt a private base-R library on /scratch4 and took 30 s to 4 min when many jobs started together,
2026-10-18), and **BLAS / OpenMP / TBB threads are capped at the job's CPU count** (otherwise each R process spawns one thread per
core of the node and array tasks crawl).

Slurm: account `yxu70`, partition `shared` (qos `normal`, 64-core 256 GB nodes, 36 h limit); `express` (8 h, 128-core
nodes) for short jobs; `parallel` (3 d) for big grids.
