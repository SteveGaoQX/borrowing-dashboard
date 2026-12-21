#!/bin/bash
#SBATCH --job-name=bd_setup
#SBATCH --account=yxu70
#SBATCH --partition=shared
#SBATCH --qos=normal
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=rockfish/logs/%x.%j.out
# One-off environment build for the dynamic borrowing engines on Rockfish. Idempotent: re-running only fills gaps.
# Submit from the checkout root: cd /scratch4/yxu70/$USER/borrowing-dashboard && sbatch rockfish/setup_env.slurm
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/rockfish/env.sh"
mkdir -p "$RENV_PATHS_LIBRARY" "$CMDSTAN_DIR"
cd "$PROJECT/engines"
echo "== cmake: $(command -v cmake || echo MISSING) $(cmake --version 2>/dev/null | head -1)"
# CRAN first: on 2026-10-18 the compute node could not read PPM's package index, and every package built from source anyway.
REPOS='c(CRAN = "https://cloud.r-project.org", PPM = "https://packagemanager.posit.co/cran/__linux__/rhel8/latest")'
echo "== 1/4 renv restore"
Rscript -e "options(repos = $REPOS, Ncpus = as.integer(Sys.getenv('R_INSTALL_NCPUS', '4'))); if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv'); renv::restore(packages = 'caret', prompt = FALSE, repos = $REPOS); renv::restore(prompt = FALSE, repos = $REPOS)" || echo "!! renv restore reported errors (see above)"
echo "== 2/4 CmdStan"
Rscript -e "options(repos = c(stan = 'https://stan-dev.r-universe.dev', $REPOS)); if (!requireNamespace('cmdstanr', quietly = TRUE)) renv::install('cmdstanr', prompt = FALSE); library(cmdstanr); ex <- Sys.getenv('CMDSTAN'); if (nzchar(ex) && dir.exists(ex)) set_cmdstan_path(ex) else install_cmdstan(dir = Sys.getenv('CMDSTAN_DIR'), cores = ${SLURM_CPUS_PER_TASK:-4}, quiet = FALSE); cat('CmdStan', as.character(cmdstan_version()), 'at', cmdstan_path(), '\n')" || echo "!! CmdStan step failed"
echo "== 3/4 CmdStan-dependent packages into the project library"
Rscript -e "options(repos = $REPOS); renv::install(c('hdbayes', 'psborrow2'), prompt = FALSE); for (p in c('hdbayes','psborrow2','cmdstanr')) cat(sprintf('%-10s %s\n', p, tryCatch(as.character(packageVersion(p)), error = function(e) '-')))" || echo "!! package install failed"
echo "== 4/4 engine self-test and test suite"
Rscript exec/run.R --selftest || true
Rscript -e 'library(testthat); res <- test_dir("tests/testthat", reporter = "summary", stop_on_failure = FALSE); df <- as.data.frame(res); cat(sprintf("\nTESTS: %d passed, %d failed, %d errors\n", sum(df$passed), sum(df$failed), sum(df$error)))' || echo "!! test suite did not run"
echo "== done $(date)"
