# Skipjack (JHU ARCH) execution — DRAFT

ARCH is folding Rockfish into its new cluster Skipjack (25% of Rockfish's nodes each on 2026-11-03, 11-17, 12-01 and 12-15).
Accounts, allocations, GPFS data (`/home`, `/data`, `/scratch4`) and software do not carry over, so this folder rebuilds the
`rockfish/` setup for Skipjack. **Written 2026-11-13 on Rockfish, before anyone in the group had a Skipjack account: nothing
here has run on Skipjack yet.** Branch `skipjack-env`; do not merge into main until `install_env.slurm` and `run_tests.slurm`
have passed on Skipjack.

## Layout on Skipjack

| What | Where | Why |
|---|---|---|
| the checkout | `~/borrowing-dashboard` (home, 100 GB per user) | ARCH: home is for code and settings; it is not in the group's 1 TB |
| rebuildable software: conda env, CmdStan, uv + Python, renv cache | `~/skipjack-soft` (`SKJ_SOFT`) | about 6 GB going by Rockfish's sizes; per user, so a full group scratch cannot break it |
| job outputs (OC grids, benchmark runs, job folders) | `/scratch/jhu/<PI>/$USER` (`SCRATCH`), also `~/scratch_<PI>` | 1 TB shared by everyone under the PI |

`<PI>` is Prof. Xu's Skipjack username, assumed to be `yxu70` (the Rockfish group name). It is also the Slurm account of the
PI's free default allocation. Set `SKJ_PI` if it differs, and `SBATCH_ACCOUNT` if we use a paid project's account instead
(`<PI>_<abbreviation>`).

## First time

```bash
# on the laptop: one master connection per day (JHU SSO approval once), which later ssh / scp / agent calls reuse
mkdir -p ~/.ssh/cm      # and in ~/.ssh/config:  Host skipjack / HostName login.arch.jhu.edu / User <JHED> /
                        #   ControlMaster auto / ControlPersist 8h / ControlPath ~/.ssh/cm/%C / ServerAliveInterval 60
ssh skipjack            # approve in the browser, press Enter, leave it open

# on Skipjack, login node
git clone git@github.com:SteveGaoQX/borrowing-dashboard.git ~/borrowing-dashboard   # needs an ssh key on Skipjack added to GitHub
cd ~/borrowing-dashboard && git checkout skipjack-env
bash skipjack/check_site.sh 2>&1 | tee ~/skipjack_site_check.txt                     # read-only: accounts, partitions, storage, modules, internet
sbatch skipjack/install_env.slurm       # 1-3 h: conda env, renv library, extra packages, CmdStan, .venv, version check
sbatch skipjack/run_tests.slurm         # must end with "TESTS: ... 0 failed, 0 errors" and pytest exit 0, as on Rockfish
```

## What differs from `rockfish/`

- **Account / partition / QoS.** `--account=yxu70` stays (now meaning the PI's username), `--partition=shared` becomes `med`
  (72 h, 108 cores and 4 GB per core per node), and the `--qos` line is gone (the account sets it). Rockfish's `express` and
  `parallel` have no Skipjack equivalent yet; the planned `low` partition (Rockfish's parallel nodes) is not open.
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
- **CmdStan 2.40.0** is built with the env's compiler (`make/local` sets CC / CXX), not the module gcc.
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

## Not known yet (check on Skipjack)

Prof. Xu's Skipjack username and account name; whether compute nodes reach the internet; Skipjack's file-count limits on
home and scratch (Rockfish's group scratch had a 2,048,000-file cap); whether scratch is purged; whether `scrontab` works;
the R / conda / gcc module names; the OS release (Rockfish: Rocky 8.8).
