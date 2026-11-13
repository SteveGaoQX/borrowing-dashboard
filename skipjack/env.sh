#!/bin/bash
# Shared environment for the Skipjack job scripts (skipjack/*.slurm). DRAFT 2026-11-13: written on Rockfish before anyone
# had a Skipjack account, so nothing here has run on Skipjack yet. skipjack/check_site.sh prints what to confirm first.
# The Rockfish version is rockfish/env.sh; the differences are listed in skipjack/README.md.
#
#   PROJECT   = the checkout a job was submitted from (sbatch is run from the checkout root), or $PROJECT if preset
#   SKJ_PI    = the PI's Skipjack username: the Slurm account of the free default allocation and the scratch folder name
#               (docs: "<PI> is your PI's username"). Assumed yxu70 as on Rockfish -- CONFIRM with
#               `sacctmgr -n -P show assoc user=$USER format=Account` once Prof. Xu has added us.
#   SCRATCH   = this user's folder in the group scratch (/scratch/jhu/<PI>, 1 TB shared by the whole group): job outputs
#   SKJ_SOFT  = rebuildable software (micromamba, the conda env, CmdStan, uv, Python, caches). Default: the home directory
#               (100 GB per user, never shared with the group, and not in the group's 1 TB). skipjack/install_env.slurm builds it.
#   R         = DYNBORROW_R=conda -> the conda env $SKJ_ENV (an exact copy of Rockfish's RWD_survival conda layer: R 4.4.1,
#               JAGS 4.3.2, conda's GCC 15.1; built by install_env.slurm); DYNBORROW_R=module -> a cluster R module
#               (SKJ_R_MODULES, e.g. "gfbf/2023b R/4.4.1-gfbf-2023b" as on Rockfish; Skipjack's module names are not known yet).
PROJECT="${PROJECT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
SKJ_PI="${SKJ_PI:-yxu70}"
SCRATCH="${DYNBORROW_SCRATCH:-/scratch/jhu/$SKJ_PI/$USER}"
SKJ_SOFT="${SKJ_SOFT:-$HOME/skipjack-soft}"
SKJ_ENV="${SKJ_ENV:-$SKJ_SOFT/envs/bd-r44}"
export PROJECT SKJ_PI SCRATCH SKJ_SOFT SKJ_ENV
if [ -z "${DYNBORROW_R:-}" ]; then
  if [ -x "$SKJ_ENV/bin/R" ]; then DYNBORROW_R=conda; else DYNBORROW_R=module; fi
fi
# Lmod is initialised in login shells only; make `module` available when this file is sourced from `ssh host 'bash -c ...'`
if ! type module >/dev/null 2>&1; then
  for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [ -r "$f" ] && source "$f" && break; done
fi
unset R_HOME R_LIBS R_LIBS_SITE
if type module >/dev/null 2>&1; then module purge >/dev/null 2>&1 || true; fi
case "$DYNBORROW_R" in
  conda)
    # No `conda activate` / `micromamba activate` at all. On Rockfish every activation ran activate.d/activate-r-base.sh
    # (`R CMD javareconf`), which rewrites lib/R/etc/Makeconf; array tasks starting together raced on it and left Makeconf
    # empty (2026-10-31). Nothing else in this env needs activating: R's own launcher finds R_HOME, Makeconf names conda's
    # compilers (x86_64-conda-linux-gnu-*) which live in $SKJ_ENV/bin, and the other two hooks (libglib, libxml2) only set
    # GSETTINGS_SCHEMA_DIR / XML_CATALOG_FILES, which R does not use.
    [ -x "$SKJ_ENV/bin/R" ] || { echo "env.sh: no R in $SKJ_ENV (run skipjack/install_env.slurm first)" >&2; exit 2; }
    unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_SHLVL
    export CONDA_PREFIX="$SKJ_ENV" CONDA_DEFAULT_ENV="$(basename "$SKJ_ENV")"
    export PATH="$SKJ_ENV/bin:$PATH"
    hash -r
    if [ "$(command -v R)" != "$SKJ_ENV/bin/R" ]; then echo "env.sh: R is $(command -v R), expected $SKJ_ENV/bin/R" >&2; exit 2; fi ;;
  module)
    [ -n "${SKJ_R_MODULES:-}" ] || { echo "env.sh: DYNBORROW_R=module needs SKJ_R_MODULES (Skipjack's R module names; see check_site.sh)" >&2; exit 2; }
    # shellcheck disable=SC2086
    module load $SKJ_R_MODULES || { echo "env.sh: module load $SKJ_R_MODULES failed" >&2; exit 2; } ;;
  *) echo "DYNBORROW_R must be conda or module (got '$DYNBORROW_R')" >&2; exit 2 ;;
esac
unset R_HOME                                   # an R module may export R_HOME; R's launcher warns about it and ignores it
export RENV_PATHS_LIBRARY="$PROJECT/engines/renv/library"
# Same reasons as rockfish/env.sh: renv's sandbox rebuilt a base-R library at every start (minutes per process under load);
# the update / sync checks only print noise in jobs.
export RENV_CONFIG_SANDBOX_ENABLED=FALSE RENV_CONFIG_UPDATES_CHECK=FALSE RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export RENV_PATHS_CACHE="${RENV_PATHS_CACHE:-$SKJ_SOFT/renv-cache}"
export R_LIBS_USER="$RENV_PATHS_LIBRARY"
export BORROWENGINES_ROOT="$PROJECT/engines"
export DYNBORROW_LOCAL_STAN=1
export DYNBORROW_LOCAL_JAGS=1    # SURV_EXNEX: JAGS 4.3.2 + rjags come with the conda env (R system library)
unset MAKEFLAGS                  # RcppParallel's bundled TBB build rejects a newer make's jobserver handshake (rockfish/env.sh)
export R_INSTALL_NCPUS="${SLURM_CPUS_PER_TASK:-4}"
# One job = the cores Slurm gave it (Skipjack's docs say the same: OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK).
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export RCPP_PARALLEL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" STAN_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
# CmdStan 2.40.0 (the version Rockfish has), built by install_env.slurm with the conda env's compiler.
export CMDSTAN_DIR="${CMDSTAN_DIR:-$SKJ_SOFT/cmdstan}"
CMD=$(ls -d "$CMDSTAN_DIR"/cmdstan-* 2>/dev/null | head -1 || true)
[ -n "$CMD" ] && export CMDSTAN="$CMD"
unset CMD
# Python: uv and its Python live under $SKJ_SOFT too; the project .venv is in the checkout as on Rockfish.
export UV_CACHE_DIR="${UV_CACHE_DIR:-$SKJ_SOFT/uv-cache}" UV_PYTHON_INSTALL_DIR="${UV_PYTHON_INSTALL_DIR:-$SKJ_SOFT/uv-python}"
[ -d "$SKJ_SOFT/bin" ] && export PATH="$PATH:$SKJ_SOFT/bin"   # uv, micromamba (after the env, so they never shadow R's tools)
mkdir -p "$RENV_PATHS_CACHE" "$PROJECT/skipjack/logs" "$SCRATCH" 2>/dev/null || true
echo "== $(date '+%F %T')  user: $USER  node: $(hostname)  cpus: ${SLURM_CPUS_PER_TASK:-?}  R(${DYNBORROW_R}): $(R --version 2>/dev/null | head -1)  project: $PROJECT  scratch: $SCRATCH  CMDSTAN: ${CMDSTAN:-none}"
