#!/bin/bash
#SBATCH --job-name=bd_tests
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=skipjack/logs/%x.%j.out
# Skipjack copy of rockfish/run_tests.slurm (DRAFT 2026-11-13, not yet run on Skipjack): account = the PI's username (default
# allocation; override with SBATCH_ACCOUNT=<account>), partition med (CPU batch, 72 h, 4 GB per core), no --qos (the account sets it).
# Engine self-test + full testthat suite on the cluster, with Stan enabled (rstan compiles, psborrow2 via CmdStan), then
# the Python suite (schemas, register, gates, runner -> R engines end to end) from the project .venv.
# Submit from the checkout root:  sbatch skipjack/run_tests.slurm
# One R test file only:           sbatch --export=ALL,FILTER=commensurate skipjack/run_tests.slurm      (skips pytest)
# Python tests only:              sbatch --export=ALL,RTESTS=0,PYTEST_ARGS=tests/test_continuous.py skipjack/run_tests.slurm
# The .venv is built by skipjack/install_env.slurm (step python), not on the login node.
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/skipjack/env.sh"
r_status=0
if [ "${RTESTS:-1}" = 1 ]; then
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
  r_status=$?
  echo "== R exit $r_status at $(date)"
fi
py_status=0
if [ "${PYTEST:-$([ -n "${FILTER:-}" ] && echo 0 || echo 1)}" = 1 ]; then
  cd "$PROJECT"
  if [ -x .venv/bin/python ]; then
    .venv/bin/python -m pytest -q -p no:cacheprovider ${PYTEST_ARGS:-}; py_status=$?
  else
    echo "== no .venv in $PROJECT: build it once on a login node (skipjack/README.md)"; py_status=1
  fi
  echo "== pytest exit $py_status at $(date)"
fi
exit $(( r_status != 0 || py_status != 0 ))
