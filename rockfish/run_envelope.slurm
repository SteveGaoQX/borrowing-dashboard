#!/bin/bash
#SBATCH --job-name=bd_run
#SBATCH --account=yxu70
#SBATCH --partition=shared
#SBATCH --qos=normal
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Runs one configuration envelope. Submit with: sbatch --export=ALL,JOB_DIR=<dir> rockfish/run_envelope.slurm
# JOB_DIR must contain envelope.json and dataset.json; result.json, stdout and stderr are written back into it.
set -uo pipefail
PROJECT=/scratch4/yxu70/qgao13/borrowing-dashboard
: "${JOB_DIR:?JOB_DIR not set}"
module purge; module load gcc anaconda3/2024.02-1
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate RWD_survival
export RENV_PATHS_LIBRARY=$PROJECT/engines/renv/library
export BORROWENGINES_ROOT=$PROJECT/engines
export DYNBORROW_LOCAL_STAN=1
CMD=$(ls -d /scratch4/yxu70/qgao13/cmdstan/cmdstan-* 2>/dev/null | tail -1); [ -n "$CMD" ] && export CMDSTAN="$CMD"
cd "$PROJECT/engines"
echo "{\"slurm_job_id\": \"${SLURM_JOB_ID:-}\", \"node\": \"$(hostname)\", \"started\": \"$(date -Is)\"}" > "$JOB_DIR/job.json"
Rscript exec/run.R --envelope "$JOB_DIR/envelope.json" --data "$JOB_DIR/dataset.json" --out "$JOB_DIR/result.json" > "$JOB_DIR/stdout.log" 2> "$JOB_DIR/stderr.log"
echo $? > "$JOB_DIR/exit_code"
