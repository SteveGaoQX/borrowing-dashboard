#!/bin/bash
#SBATCH --job-name=bd_tests
#SBATCH --account=yxu70
#SBATCH --partition=shared
#SBATCH --qos=normal
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=rockfish/logs/%x.%j.out
# Engine self-test + full testthat suite on the cluster, with Stan enabled (rstan compiles, psborrow2 via CmdStan).
# Submit from the checkout root:  sbatch rockfish/run_tests.slurm
# One test file only:             sbatch --export=ALL,FILTER=commensurate rockfish/run_tests.slurm
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/rockfish/env.sh"
cd "$PROJECT/engines"
echo "== filter: ${FILTER:-<all>}"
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
