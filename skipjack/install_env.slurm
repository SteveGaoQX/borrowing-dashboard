#!/bin/bash
#SBATCH --job-name=bd_install
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=skipjack/logs/%x.%j.out
# Rebuild the whole engine environment on Skipjack, the same versions as Rockfish on 2026-11-13 (run on Skipjack
# 2026-11-29: about 25 min on 8 cores). Idempotent: every step skips what is already there, so a failed run can simply be resubmitted.
# Account = the PI's username (default allocation; override with SBATCH_ACCOUNT=<account>); partition med; no --qos.
# Installs run in a job, not on the login node (ARCH: no heavy work on login nodes). Submit from the checkout root:
#   sbatch skipjack/install_env.slurm                        all steps
#   sbatch --export=ALL,STEPS="cmdstan python" skipjack/install_env.slurm     only some steps
# Steps, in order:
#   conda   micromamba -> $SKJ_ENV from skipjack/conda-RWD_survival.explicit.txt: the exact conda packages (URL + build) of
#           Rockfish's ~/.conda/envs/RWD_survival (R 4.4.1, JAGS 4.3.2, r-rjags 4-17, R2jags 0.8-9, OpenBLAS 0.3.30, conda's
#           GCC 15.1), plus cmake (RcppParallel needs it; Rockfish took it from a module). Then Makeconf / ldpaths are copied to
#           $SKJ_SOFT/backup with their sha256 (the javareconf race of 2026-10-31).
#   renv    renv::restore() of engines/renv.lock into engines/renv/library (103 packages, built from source as on Rockfish)
#   extra   the 18 packages Rockfish's project library has beyond the lockfile, at Rockfish's versions (cmdstanr 0.9.0,
#           hdbayes 0.2.0, psborrow2 0.0.5.1 and their dependencies)
#   cmdstan CmdStan 2.40.0 from GitHub, built with the env's compiler into $CMDSTAN_DIR
#   python  uv 0.13.5 -> a managed CPython 3.11.7 (Rockfish's .venv used 3.11.7) -> uv sync --frozen --all-extras (.venv)
#   check   print the versions that matter and compare them with Rockfish's; then run skipjack/run_tests.slurm
# Needs internet from the compute node (conda.anaconda.org, cloud.r-project.org, github.com, astral.sh, micro.mamba.pm);
# skipjack/check_site.sh tests that. Where it is missing, run the same commands in an `interact` session that has it, or ask ARCH.
set -uo pipefail
PROJECT="${PROJECT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
STEPS="${STEPS:-conda renv extra cmdstan python check}"
SKJ_SOFT="${SKJ_SOFT:-$HOME/skipjack-soft}"; SKJ_ENV="${SKJ_ENV:-$SKJ_SOFT/envs/bd-r44}"
export SKJ_SOFT SKJ_ENV
NCPU="${SLURM_CPUS_PER_TASK:-4}"
CRAN="${DYNBORROW_CRAN:-https://cloud.r-project.org}"
mkdir -p "$SKJ_SOFT/bin" "$SKJ_SOFT/backup" "$PROJECT/skipjack/logs"
has() { case " $STEPS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
fail=0; step_fail() { echo "!! step $1 failed"; fail=1; }

# ---- conda ---------------------------------------------------------------------------------------------------------
if has conda; then
  echo "== conda: $SKJ_ENV"
  export MAMBA_ROOT_PREFIX="$SKJ_SOFT/mamba"
  MM="$SKJ_SOFT/bin/micromamba"
  if [ ! -x "$MM" ]; then
    # MICROMAMBA_URL may point at a pinned release; the default is the current static linux-64 build.
    url="${MICROMAMBA_URL:-https://micro.mamba.pm/api/micromamba/linux-64/latest}"
    (cd "$SKJ_SOFT" && curl -fsSL "$url" | tar -xj bin/micromamba) || step_fail "conda (download micromamba from $url)"
  fi
  if [ -x "$MM" ] && [ ! -x "$SKJ_ENV/bin/R" ]; then
    "$MM" create -y -p "$SKJ_ENV" --file "$PROJECT/skipjack/conda-RWD_survival.explicit.txt" || step_fail "conda (create from explicit list)"
  fi
  if [ -x "$SKJ_ENV/bin/R" ] && [ ! -x "$SKJ_ENV/bin/cmake" ]; then
    "$MM" install -y -p "$SKJ_ENV" -c conda-forge --freeze-installed "cmake>=3.27,<4" || step_fail "conda (cmake)"
  fi
  if [ -x "$SKJ_ENV/bin/R" ]; then
    "$MM" clean -a -y >/dev/null 2>&1 || true        # drop the package cache (about 1 GB on Rockfish)
    for f in Makeconf ldpaths; do
      src="$SKJ_ENV/lib/R/etc/$f"
      [ -s "$src" ] && [ ! -e "$SKJ_SOFT/backup/$f.orig" ] && cp -p "$src" "$SKJ_SOFT/backup/$f.orig"
    done
    (cd "$SKJ_SOFT/backup" && sha256sum Makeconf.orig ldpaths.orig 2>/dev/null > SHA256SUMS)
    echo "   R: $("$SKJ_ENV/bin/R" --version | head -1);  Makeconf $(wc -c < "$SKJ_ENV/lib/R/etc/Makeconf") bytes (Rockfish: 15,254)"
  fi
fi

# Everything below uses the shared job environment.
source "$PROJECT/skipjack/env.sh" || exit 2
mkdir -p "$RENV_PATHS_LIBRARY" "$CMDSTAN_DIR"

# ---- renv ----------------------------------------------------------------------------------------------------------
if has renv; then
  echo "== renv restore (engines/renv.lock; lockfile R 4.5.1, env R 4.4.1: the same mismatch Rockfish has, versions are pinned)"
  (cd "$PROJECT/engines" && Rscript -e "options(repos = c(CRAN = '$CRAN'), Ncpus = $NCPU); renv::restore(packages = 'caret', prompt = FALSE); renv::restore(prompt = FALSE)") || step_fail renv   # caret first: SelectiveIntegrative imports it without listing it
fi

# ---- extra ---------------------------------------------------------------------------------------------------------
if has extra; then
  echo "== extra packages at Rockfish's versions"
  # Rockfish's engines/renv/library on 2026-11-13 (everything there that renv.lock does not list).
  EXTRA='c("bridgesampling@1.2-1", "Brobdingnag@1.3-1", "data.table@1.18.6.1", "digest@0.6.39", "enrichwith@0.6",
           "formula.tools@1.7.1", "future@1.80.0", "globals@0.20.0", "instantiate@0.2.4", "listenv@1.1.0",
           "operator.tools@1.6.3.1", "parallelly@1.48.0", "simsurv@1.0.1", "spatial@7.3-18", "yaml@2.3.12",
           "stan-dev/cmdstanr@v0.9.0", "hdbayes@0.2.0", "psborrow2@0.0.5.1")'
  (cd "$PROJECT/engines" && Rscript -e "options(repos = c(CRAN = '$CRAN'), Ncpus = $NCPU); renv::install($EXTRA, prompt = FALSE)") || step_fail extra
fi

# ---- cmdstan -------------------------------------------------------------------------------------------------------
if has cmdstan; then
  V="${CMDSTAN_VERSION:-2.40.0}"; D="$CMDSTAN_DIR/cmdstan-$V"
  echo "== CmdStan $V in $D"
  if [ ! -x "$D/bin/stanc" ]; then
    # Download and extract into a temporary folder and move it into place only when complete (marker .extracted), so an
    # interrupted download is fetched again on the next run instead of being built half-extracted.
    if [ ! -f "$D/.extracted" ]; then
      rm -rf "$D" "$D.part" && mkdir -p "$D.part" \
        && curl -fsSL "https://github.com/stan-dev/cmdstan/releases/download/v$V/cmdstan-$V.tar.gz" | tar -xz -C "$D.part" \
        && mv "$D.part/cmdstan-$V" "$D" && rm -rf "$D.part" && touch "$D/.extracted" \
        || { rm -rf "$D.part"; step_fail "cmdstan (download)"; }
    fi
    if [ -f "$D/.extracted" ]; then
      if [ "${DYNBORROW_R:-}" = conda ]; then
        # The conda env's compiler, the same one R uses (Makeconf), so rstan and CmdStan models are built alike.
        # TBB_CXX_TYPE: Stan's bundled TBB recognises only compilers named gcc or clang (Skipjack, 2026-11-29: "Need to set
        # TBB_CXX_TYPE for non-standard compiler"); conda's x86_64-conda-linux-gnu-c++ is GCC 15.1.
        printf 'CC=%s\nCXX=%s\nTBB_CXX_TYPE=gcc\nCXXFLAGS += -Wno-deprecated-declarations\n' \
          "$SKJ_ENV/bin/x86_64-conda-linux-gnu-cc" "$SKJ_ENV/bin/x86_64-conda-linux-gnu-c++" > "$D/make/local"
      else
        # module mode: the loaded toolchain's gcc / g++ from PATH (names TBB recognises)
        printf 'CXXFLAGS += -Wno-deprecated-declarations\n' > "$D/make/local"
      fi
      (cd "$D" && make build -j"$NCPU") || step_fail "cmdstan (make build)"
    fi
  fi
  if [ -x "$D/bin/stanc" ]; then
    export CMDSTAN="$D"
    (cd "$D" && make -s examples/bernoulli/bernoulli >/dev/null && examples/bernoulli/bernoulli sample \
       data file=examples/bernoulli/bernoulli.data.json output file="${TMPDIR:-/tmp}/bern_$$.csv" >/dev/null && echo "   bernoulli example: ok") \
       || step_fail "cmdstan (example model)"
    rm -f "${TMPDIR:-/tmp}/bern_$$.csv"
  fi
fi

# ---- python --------------------------------------------------------------------------------------------------------
if has python; then
  echo "== Python: uv 0.13.5, CPython 3.11.7, .venv from uv.lock"
  if [ ! -x "$SKJ_SOFT/bin/uv" ]; then
    curl -LsSf https://astral.sh/uv/0.13.5/install.sh | env UV_INSTALL_DIR="$SKJ_SOFT/bin" UV_NO_MODIFY_PATH=1 sh || step_fail "python (uv)"
  fi
  # only-managed: never pick up the conda env's Python 3.13, which is first on PATH
  (cd "$PROJECT" && UV_PYTHON_PREFERENCE=only-managed "$SKJ_SOFT/bin/uv" sync --frozen --all-extras --python 3.11.7) || step_fail "python (uv sync)"
fi

# ---- check ---------------------------------------------------------------------------------------------------------
if has check; then
  echo "== check (Rockfish 2026-11-13 in brackets)"
  (cd "$PROJECT/engines" && Rscript -e '
    want <- c(RBesT = "1.12-0", rstan = "2.32.7", StanHeaders = "2.39.1", cmdstanr = "0.9.0", hdbayes = "0.2.0",
              psborrow2 = "0.0.5.1", BayesPPD = "1.1.3", NPP = "0.7.0", SAMprior = "3.0.0", psrwe = "3.2-2", bayesDP = "1.3.8",
              rjags = "4-17", R2jags = "0.8-9", survival = "3.8-3", renv = "1.3.1", testthat = "3.3.2")
    cat(R.version.string, "[R version 4.4.1]\n")
    for (p in names(want)) {
      got <- tryCatch(as.character(packageVersion(p)), error = function(e) "MISSING")
      ok <- identical(package_version(got, strict = FALSE), package_version(want[[p]], strict = FALSE))
      cat(sprintf("%-12s %-10s [%s]%s\n", p, got, want[[p]], if (isTRUE(ok)) "" else "   <-- differs"))
    }
    if (requireNamespace("rjags", quietly = TRUE)) cat("JAGS", as.character(rjags::jags.version()), "[4.3.2]\n")
    if (requireNamespace("cmdstanr", quietly = TRUE)) cat("CmdStan", tryCatch(as.character(cmdstanr::cmdstan_version()), error = function(e) "not found"), "[2.40.0]\n")
  ') || step_fail check
  [ -x "$PROJECT/.venv/bin/python" ] && "$PROJECT/.venv/bin/python" -c 'import sys, dynborrow; print("python", sys.version.split()[0], "[3.11.7]; dynborrow imports")' || step_fail "check (python)"
  echo "   next: sbatch skipjack/run_tests.slurm   (Rockfish's suite must end with 0 failed, 0 errors)"
fi
echo "== done $(date)  status $fail"
exit $fail
