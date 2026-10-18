#!/bin/bash
#SBATCH --job-name=bd_tests
#SBATCH --account=yxu70
#SBATCH --partition=shared
#SBATCH --qos=normal
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/scratch4/yxu70/qgao13/borrowing-dashboard/rockfish/logs/%x.%j.out
# Engine self-test + full testthat suite on the cluster, with Stan enabled (rstan compiles, psborrow2 via CmdStan).
# Usage: sbatch rockfish/run_tests.slurm              (all files)
#        sbatch --export=ALL,FILTER=commensurate rockfish/run_tests.slurm   (one test file, testthat filter)
set -uo pipefail
PROJECT=/scratch4/yxu70/qgao13/borrowing-dashboard
module purge; module load gcc anaconda3/2024.02-1
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate RWD_survival
export RENV_PATHS_LIBRARY=$PROJECT/engines/renv/library
export BORROWENGINES_ROOT=$PROJECT/engines
export DYNBORROW_LOCAL_STAN=1
CMD=$(ls -d /scratch4/yxu70/qgao13/cmdstan/cmdstan-* 2>/dev/null | tail -1); [ -n "$CMD" ] && export CMDSTAN="$CMD"
cd "$PROJECT/engines"
echo "== node: $(hostname)  cpus: ${SLURM_CPUS_PER_TASK:-?}  R: $(R --version | head -1)  CMDSTAN: ${CMDSTAN:-none}  filter: ${FILTER:-<all>}"
Rscript exec/run.R --selftest || true
Rscript -e '
  library(testthat)
  f <- Sys.getenv("FILTER", ""); if (!nzchar(f)) f <- NULL
  res <- test_dir("tests/testthat", filter = f, reporter = "summary", stop_on_failure = FALSE)
  df <- as.data.frame(res)
  agg <- aggregate(cbind(passed, failed, error = as.integer(error), skipped = as.integer(skipped)) ~ file, df, sum)
  print(agg, row.names = FALSE)
  cat(sprintf("\nTESTS: %d passed, %d failed, %d errors, %d skipped (%.0fs)\n", sum(df$passed), sum(df$failed), sum(df$error), sum(df$skipped), sum(df$real)))
  quit(status = as.integer(sum(df$failed) + sum(df$error) > 0))
'
echo "== exit $? at $(date)"
