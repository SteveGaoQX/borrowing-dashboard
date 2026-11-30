# Skipjack (JHU ARCH) execution

The counterpart of `rockfish/` for Skipjack, the ARCH cluster that replaces Rockfish (Rockfish's last nodes move on
2026-12-15; accounts, allocations, data and software do not carry over). Tested on Skipjack on 2026-11-29:
`install_env.slurm` built the environment, CmdStan's example model ran, and `run_tests.slurm` on main b4b223e gave
`TESTS: 2422 passed, 0 failed, 0 errors, 0 skipped` and `395 passed` (node csr061, 26 min), the same counts as the Mac mini.

## Layout on Skipjack

| What | Where | Why |
|---|---|---|
| the checkout | `~/borrowing-dashboard` (home, 100 GB per user) | ARCH: home is for code and settings; it is not in the group's 1 TB |
| rebuildable software: conda env, CmdStan, uv + Python, renv cache | `~/skipjack-soft` (`SKJ_SOFT`) | about 6 GB going by Rockfish's sizes; per user, so a full group scratch cannot break it |
| job outputs (OC grids, benchmark runs, job folders) | `/scratch/jhu/<PI>/$USER` (`SCRATCH`), also `~/scratch_<PI>` | 1 TB shared by everyone under the PI |

`<PI>` is `yxu70`: Prof. Xu's username, the Slurm account of the allocation (ARCH portal project 368, "Yanxun Xu's
Project"; QOS `scavenger`, no charge) and the group scratch folder `/scratch/jhu/yxu70` (1 TB shared). A member can log in
only after the PI has added them to a project that holds an active allocation; a connection opened before that stays
refused, so open a new one. Set `SKJ_PI` / `SBATCH_ACCOUNT` only for another project's account.

## First time

```bash
# on your own machine: one master connection (ssh prints a device-login link and code; approve it in the browser
# within about two minutes, then press Enter); later ssh / scp / sbatch calls reuse it
mkdir -p ~/.ssh/cm
ssh -o ControlMaster=yes -o ControlPath=~/.ssh/cm/skipjack -o ControlPersist=24h <JHED>@login.arch.jhu.edu

# on Skipjack, login node
git clone git@github.com:SteveGaoQX/borrowing-dashboard.git ~/borrowing-dashboard   # needs an ssh key on Skipjack added to
# GitHub; without one, `git bundle create kit.bundle main` on your machine, scp it over and `git clone kit.bundle`
bash skipjack/check_site.sh 2>&1 | tee ~/skipjack_site_check.txt                     # read-only: accounts, partitions, storage, modules, internet
sbatch skipjack/install_env.slurm       # about 25 min on 8 cores: conda env, renv library, extra packages, CmdStan, .venv, version check
sbatch skipjack/run_tests.slurm         # must end with "TESTS: ... 0 failed, 0 errors" and pytest exit 0, as on Rockfish
```

## What differs from `rockfish/`

- **Account / partition / QoS.** `--account=yxu70` stays (now meaning the PI's username), `--partition=shared` becomes `med`
  (72 h; 74 nodes of 112 cores), and the `--qos` line is gone (the account sets it). `low` (432 nodes of 48 cores, 72 h) is
  open too. Slurm commands need a login shell over ssh (`bash -lc "sbatch …"`).
- **R.** Rockfish used Steve's conda env `RWD_survival` (made by hand) plus the cluster's modules for gcc and cmake. Skipjack
  gets the same conda packages from an exact list (`conda-RWD_survival.explicit.txt`: 280 package URLs, read from Rockfish's
  `conda-meta` on 2026-11-13) installed by micromamba into `~/skipjack-soft/envs/bd-r44`, plus cmake. No module is needed: the
  env carries its own GCC 15.1 (`x86_64-conda-linux-gnu-*`), make, JAGS and OpenBLAS. `DYNBORROW_R=module` with
  `SKJ_R_MODULES="<toolchain> <R module>"` uses a cluster R instead, once `check_site.sh` shows what Skipjack has.
- **No activation hooks.** `env.sh` puts the env's `bin` first on PATH instead of `conda activate`, so `R CMD javareconf`
  never runs at job start (the cause of the empty Makeconf on 2026-10-31). `install_env.slurm` keeps a copy of the first
  Makeconf and ldpaths in `~/skipjack-soft/backup/` with their sha256.
- **Project library.** `renv::restore()` of `engines/renv.lock`, then the 18 packages Rockfish's library has beyond the
  lockfile, pinned to Rockfish's versions (cmdstanr 0.9.0, hdbayes 0.2.0, psborrow2 0.0.5.1 and dependencies). The 7 lockfile
  packages Rockfish took from conda's base library (KernSmooth, Matrix, MatrixModels, SparseM, lattice, quantreg, survival;
  same versions) are restored into the project library here.
- **CmdStan 2.40.0** is built with the env's compiler (`make/local` sets CC / CXX and `TBB_CXX_TYPE=gcc`, without which
  Stan's bundled TBB refuses conda's `x86_64-conda-linux-gnu-c++`), not the module gcc.
- **Python.** uv 0.13.5 installs a managed CPython 3.11.7 (Rockfish used anaconda's 3.11.7) and syncs `.venv` from `uv.lock`
  inside the install job; no `pip install --user uv` on a login node.
- **Login node rules.** ARCH stops Claude Code, Codex and VS Code servers running on login nodes; plain ssh commands, editing,
  `git`, `sbatch` and light compiling are allowed. Long agent sessions belong in the `agentic` partition (7 days, 3 cores, one
  job per user). Every login needs JHU SSO approval, hence the ControlMaster connection above; `ssh -o BatchMode=yes` works only
  while it is open.
- **Remote runner.** `src/dynborrow/engine/remote.py` submits `rockfish/run_envelope.slurm` by a fixed path; pointing the
  laptop at Skipjack needs that path made configurable (not done on this branch) plus `.env`:
  `DYNBORROW_ROCKFISH_HOST=skipjack`, `DYNBORROW_ROCKFISH_PROJECT=/home/jhu/<JHED>/borrowing-dashboard`,
  `DYNBORROW_ROCKFISH_JOBS=/scratch/jhu/<PI>/<JHED>/borrowing-jobs`.
- **Backups.** `backup.slurm` snapshots the scratch folder into `~/backups/skipjack-scratch-$USER` with `rockfish/backup.sh`.

## Files

- `env.sh` — sourced by every job script (paths, R, renv, CmdStan, uv, thread caps).
- `install_env.slurm` — the rebuild; `STEPS="conda renv extra cmdstan python check"` (any subset).
- `check_site.sh` — read-only first look at the cluster.
- `conda-RWD_survival.explicit.txt` — the conda layer, `@EXPLICIT` format.
- `run_tests.slurm`, `run_envelope.slurm`, `oc_array.slurm`, `oc_bundle.slurm`, `oc_ps_sam.slurm`, `run_app.slurm`,
  `backup.slurm` — the `rockfish/` scripts with the changes above.

## Facts checked on Skipjack (2026-11-29)

- Compute nodes reach GitHub, CRAN, conda, astral.sh and micro.mamba.pm.
- Home `/home/jhu/$USER` (100 GB) and scratch are on Weka; no per-user file-count cap like Rockfish's.
- Moving data from Rockfish: Globus, "Rockfish dtn01 user data" to "Skipjack JHU JHED Homes" (paths `/home/<JHED>/…` on the
  source, `/<JHED>/…` on the destination). Globus skips symlinks; never select the home links to the group folders
  (`data_yxu70`, `scr4_yxu70`), which pull in every member's files.

Not checked yet: whether scratch is purged, whether `scrontab` works.
