#!/bin/bash
#SBATCH --job-name=bd_ocps
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=skipjack/logs/%x.%A_%a.out
# Skipjack copy of rockfish/oc_ps_sam.slurm (DRAFT 2026-11-13, not yet run on Skipjack): account = the PI's username (default
# allocation; override with SBATCH_ACCOUNT=<account>), partition med (CPU batch, 72 h, 4 GB per core), no --qos (the account sets it).
# PS_SAM operating characteristics: one array task = one cell of scripts/run_oc_ps_sam.py (index = SLURM_ARRAY_TASK_ID,
# 0-based; `.venv/bin/python scripts/run_oc_ps_sam.py cells` lists them). Each task writes OUT_DIR/<cell>.oc.json and
# <cell>.reps.csv.gz (two files per cell: Rockfish's group quota counted files); the replicate data stay in node-local
# temporary storage. Collect with scripts/run_oc_ps_sam.py collect OUT_DIR. Submit from the checkout root:
#   sbatch --array=0-61 --export=ALL,OUT_DIR=/scratch/jhu/yxu70/$USER/borrowing-oc/ps_sam_v1[,REPS=1000] skipjack/oc_ps_sam.slurm
# SCRIPT=scripts/calibrate_oc_covariate.py runs that script's tasks instead (the covariate methods at a matched type I
# error, fixed history; 200 tasks, REPS=2000, about 1 h each: add --time=03:00:00); MODE=validate then runs its 40
# validation tasks (the chosen settings on fresh current-trial data).
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/skipjack/env.sh"
: "${OUT_DIR:?set OUT_DIR=<result folder>}"
export TMPDIR="${TMPDIR:-/tmp}"
cd "$PROJECT"
.venv/bin/python "${SCRIPT:-scripts/run_oc_ps_sam.py}" "${MODE:-run}" "$SLURM_ARRAY_TASK_ID" "$OUT_DIR" "${REPS:-1000}"
rc=$?; echo "== exit $rc at $(date)"; exit $rc
