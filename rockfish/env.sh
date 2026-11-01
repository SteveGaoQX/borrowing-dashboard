#!/bin/bash
# Shared environment for the Rockfish job scripts. Sourced by setup_env / run_tests / run_envelope / backup.
# Works for any member of group yxu70: nothing here is tied to one account.
#   PROJECT  = the checkout a job was submitted from (sbatch is run from the checkout root), or $PROJECT if preset
#   SCRATCH  = this user's area on the group allocation (/scratch4/yxu70/$USER); renv cache, CmdStan and job folders live here
#   R        = DYNBORROW_R=conda -> the personal conda env RWD_survival (Steve's; R 4.4.1); DYNBORROW_R=module -> the
#              cluster module R/4.4.1-gfbf-2023b (default for everyone else). Auto: conda if ~/.conda/envs/RWD_survival exists.
PROJECT="${PROJECT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
SCRATCH="${DYNBORROW_SCRATCH:-/scratch4/yxu70/$USER}"
if [ -z "${DYNBORROW_R:-}" ]; then
  if [ -d "$HOME/.conda/envs/RWD_survival" ]; then DYNBORROW_R=conda; else DYNBORROW_R=module; fi
fi
# Lmod is initialised in login shells only; make `module` available when this file is sourced from `ssh host 'bash -c ...'`
if ! type module >/dev/null 2>&1; then
  for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do [ -r "$f" ] && source "$f" && break; done
fi
unset R_HOME                                   # a stale R_HOME in the login environment makes R warn and can misroute
module purge
case "$DYNBORROW_R" in
  conda)
    module load gcc anaconda3/2024.02-1
    source "$(conda info --base)/etc/profile.d/conda.sh"
    # Not `conda activate`: that sources the env's activate.d/activate-r-base.sh, which runs `R CMD javareconf` and rewrites
    # lib/R/etc/Makeconf and ldpaths at every activation. Array tasks starting together raced on that rewrite and left
    # Makeconf empty (2026-10-31 23:32 to 11-01 01:06): nothing could compile until it was restored. So: conda's own
    # activation commands minus that one script (the project uses no Java; Makeconf stays as javareconf last wrote it).
    activation=$(conda shell.bash activate RWD_survival) || { echo "conda shell.bash activate RWD_survival failed" >&2; exit 2; }
    unset CONDA_PREFIX CONDA_DEFAULT_ENV      # set again only by the activation below, never inherited
    activation=$(printf '%s\n' "$activation" | grep -vx '\. "[^"]*/etc/conda/activate\.d/activate-r-base\.sh"')
    case "$activation" in *activate-r-base.sh*)    # conda printed the hook differently: stop rather than race again
      echo "env.sh: could not drop activate-r-base.sh from the conda activation; see the comment above" >&2; exit 2 ;; esac
    eval "$activation" || { echo "activating the conda env RWD_survival failed" >&2; exit 2; }
    unset activation; hash -r
    if [ "${CONDA_DEFAULT_ENV:-}" != RWD_survival ] || [ "$(command -v R)" != "${CONDA_PREFIX:-/nonexistent}/bin/R" ]; then
      echo "could not activate the conda env RWD_survival (env '${CONDA_DEFAULT_ENV:-}', R '$(command -v R)')" >&2; exit 2
    fi ;;
  module)
    module load gfbf/2023b R/4.4.1-gfbf-2023b ;;   # Lmod hierarchy: the toolchain first, then R (GCC 13.2, OpenBLAS)
  *) echo "DYNBORROW_R must be conda or module (got '$DYNBORROW_R')" >&2; exit 2 ;;
esac
module load cmake/3.27.7 2>/dev/null || module load cmake 2>/dev/null || true   # RcppParallel's configure needs cmake >= 3.5
unset R_HOME                                   # the R module exports R_HOME; R's launcher warns about it on every call and ignores it anyway
export RENV_PATHS_LIBRARY="$PROJECT/engines/renv/library"
# renv's sandbox (a private copy of the base-R library) is built at every activation; on /scratch4 with many concurrent
# R processes that took minutes per process ("renv took longer than expected (30 seconds) to activate the sandbox").
# The project library is complete, so the sandbox adds nothing here. The update / sync checks only print noise in jobs.
export RENV_CONFIG_SANDBOX_ENABLED=FALSE RENV_CONFIG_UPDATES_CHECK=FALSE RENV_CONFIG_SYNCHRONIZED_CHECK=FALSE
export RENV_PATHS_CACHE="$SCRATCH/renv-cache"
export R_LIBS_USER="$RENV_PATHS_LIBRARY"
export BORROWENGINES_ROOT="$PROJECT/engines"
export DYNBORROW_LOCAL_STAN=1
export DYNBORROW_LOCAL_JAGS=1    # SURV_EXNEX: JAGS 4.3.2 + rjags come with the conda env RWD_survival (R system library)
# Do NOT export MAKEFLAGS=-jN: RcppParallel's bundled TBB build runs an older sub-make that rejects the jobserver
# handshake of a newer make ('invalid --jobserver-auth string fifo:...'). Parallelism comes from R_INSTALL_NCPUS / Ncpus.
unset MAKEFLAGS
export R_INSTALL_NCPUS="${SLURM_CPUS_PER_TASK:-4}"
# One job = the cores Slurm gave it: cap BLAS / OpenMP / TBB threads, otherwise every R process spawns one thread per
# core of the node and 40 array tasks on one node crawl (and so does every other job on it).
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export RCPP_PARALLEL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" STAN_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
# CmdStan: an install under $SCRATCH/cmdstan if present, else the group-readable one under qgao13 (read-only is fine:
# cmdstanr compiles models next to the .stan file, not inside CmdStan). setup_env installs into CMDSTAN_DIR when neither exists.
export CMDSTAN_DIR="${CMDSTAN_DIR:-$SCRATCH/cmdstan}"
CMD=$(ls -d "$CMDSTAN_DIR"/cmdstan-* /scratch4/yxu70/qgao13/cmdstan/cmdstan-* 2>/dev/null | head -1 || true)
[ -n "$CMD" ] && export CMDSTAN="$CMD"
mkdir -p "$RENV_PATHS_CACHE" "$PROJECT/rockfish/logs"
echo "== $(date '+%F %T')  user: $USER  node: $(hostname)  cpus: ${SLURM_CPUS_PER_TASK:-?}  R(${DYNBORROW_R}): $(R --version 2>/dev/null | head -1)  project: $PROJECT  CMDSTAN: ${CMDSTAN:-none}"
