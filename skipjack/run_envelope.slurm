#!/bin/bash
#SBATCH --job-name=bd_run
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=skipjack/logs/%x.%j.out
# Skipjack copy of rockfish/run_envelope.slurm (DRAFT 2026-11-13, not yet run on Skipjack): account = the PI's username (default
# allocation; override with SBATCH_ACCOUNT=<account>), partition med (CPU batch, 72 h, 4 GB per core), no --qos (the account sets it).
# Runs one configuration envelope. The remote runner submits it from the checkout root:
#   cd <project> && sbatch --export=ALL,JOB_DIR=<dir> skipjack/run_envelope.slurm
# JOB_DIR must contain envelope.json and dataset.json; result.json, stdout and stderr are written back into it.
set -uo pipefail
: "${JOB_DIR:?JOB_DIR not set}"
source "${SLURM_SUBMIT_DIR:-$(pwd)}/skipjack/env.sh"
cd "$PROJECT/engines"
echo "{\"slurm_job_id\": \"${SLURM_JOB_ID:-}\", \"node\": \"$(hostname)\", \"user\": \"$USER\", \"project\": \"$PROJECT\", \"started\": \"$(date -Is)\"}" > "$JOB_DIR/job.json"
Rscript exec/run.R --envelope "$JOB_DIR/envelope.json" --data "$JOB_DIR/dataset.json" --out "$JOB_DIR/result.json" > "$JOB_DIR/stdout.log" 2> "$JOB_DIR/stderr.log"
echo $? > "$JOB_DIR/exit_code"
