# Rockfish (JHU ARCH) execution

Project checkout on the cluster: `/scratch4/yxu70/qgao13/borrowing-dashboard` (the group's `/data/yxu70` quota was full on
2026-10-18, so everything lives on scratch4; the renv library and CmdStan can be rebuilt with `setup_env.slurm` if scratch is purged).
**Since 2026-10-26 this checkout is the project's only working copy** (Steve's decision): code is edited, tested
(`sbatch rockfish/run_tests.slurm`) and committed here, and pushed to GitHub from here (`ssh -T git@github.com` works for
qgao13); the laptop no longer edits, it only pulls from GitHub to run the dashboard UI. Before that the checkout was a tar
mirror of the laptop (`sync.sh`, now retired), and keeping laptop, Rockfish and GitHub in step was the problem.
`/scratch4` is purged about every three months (Steve, 2026-10-26), so commit and push at the end of every piece of work:
GitHub is the lasting copy, and it is cold-copied every 3 days to the T7 drive on Steve's Mac mini
(`/Volumes/T7/github_coldcopy`: a mirror, a dated `git bundle` with the full history and a plain-file archive per copy;
launchd job `com.stevegao.github-coldcopy`, script `~/.local/bin/github_coldcopy.zsh` on the mini). The daily
`backup.slurm` snapshot into the Rockfish home directory is the second line of defence for uncommitted work. Files that only the old mirror had (stale vendored-package files) were moved, not deleted, to
`/scratch4/yxu70/qgao13/stale-checkout-files-2026-10-26/` when the checkout was switched.
Job folders: `/scratch4/yxu70/qgao13/borrowing-jobs/<run_id>/`.
R comes from the shared conda environment `RWD_survival` (R 4.4.1); the project keeps its **own** renv library under
`engines/renv/library` so the shared environment is never modified. CmdStan is installed once under `/scratch4/yxu70/qgao13/cmdstan`.

- `env.sh` — shared environment, sourced by every job script: project = the checkout you submit from, scratch area =
  `/scratch4/yxu70/$USER`, R = the personal conda env `RWD_survival` when the user has one (Steve) else the cluster module
  `R/4.4.1-gfbf-2023b` (`DYNBORROW_R=conda|module` overrides), CmdStan = own install or the group-readable one under `qgao13`.
  The conda env is activated with conda's own activation commands minus `activate-r-base.sh`, whose `R CMD javareconf`
  rewrites the env's `lib/R/etc/Makeconf` at every activation; concurrent array tasks raced on it and left it empty on
  2026-10-31 (backups of both versions in `~/makeconf_backup_2026-11-01/` of `qgao13`).
- `setup_env.slurm` — one-off: restore the renv library (CRAN first, PPM fallback), install or locate CmdStan, add
  cmdstanr / hdbayes / psborrow2 to the project library, run the engine test suite. Submit from the checkout root:
  `sbatch rockfish/setup_env.slurm`.
- `run_envelope.slurm` — runs one configuration envelope through `engines/exec/run.R` (used by the remote runner).
- `run_tests.slurm` — engine self-test + the full testthat suite with Stan enabled (rstan compiles on the node, psborrow2 runs
  through CmdStan), then the Python suite (pytest) from the project `.venv`. `sbatch rockfish/run_tests.slurm`; one R file only:
  `sbatch --export=ALL,FILTER=commensurate rockfish/run_tests.slurm` (skips pytest); Python only:
  `sbatch --export=ALL,RTESTS=0,PYTEST_ARGS=tests/test_continuous.py rockfish/run_tests.slurm`. Result in `rockfish/logs/bd_tests.<job>.out`.
- Python environment: `.venv` in the checkout, built once on a login node from `uv.lock` with the cluster's anaconda Python 3.11:
  `pip install --user uv` (once), then `UV_CACHE_DIR=/scratch4/yxu70/qgao13/uv-cache ~/.local/bin/uv sync --frozen --all-extras --python "$(which python3)"`
  (2026-10-26; rerun after `uv.lock` changes).
  This is where the Stan-dependent tests run today: the laptop skips them (`DYNBORROW_LOCAL_STAN` unset) and CI has no CmdStan; any computer with CmdStan can run them too.
- `run_app.slurm` — the dashboard on a compute node, to look at the pages from the laptop: `sbatch rockfish/run_app.slurm`,
  read the node in `rockfish/logs/bd_app.<job>.out`, then on the laptop `ssh -N -L 8777:<node>:8766 rockfish` and open
  http://localhost:8777; `scancel <job>` when done. Configurations run on that node; the planning agent has no login there,
  so use **Compare every available method** on the Plan page (the program drafts that plan without a model).
- `sync.sh` — retired 2026-10-26: it copied the laptop working tree over this checkout and would now overwrite work done here;
  it refuses to run unless `FORCE_LAPTOP_TO_ROCKFISH=1`.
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

Each person works from their **own clone** under their own scratch directory and exchanges code through GitHub, where CI runs.
Steve's checkout `/scratch4/yxu70/qgao13/borrowing-dashboard` is his own working copy (edited by him and his agent, pushed to
GitHub from there): group-readable, not writable for others, so do not work in it.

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
