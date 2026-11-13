#!/bin/bash
#SBATCH --job-name=bd_oc
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=skipjack/logs/%x.%A_%a.out
# Skipjack copy of rockfish/oc_array.slurm (DRAFT 2026-11-13, not yet run on Skipjack): account = the PI's username (default
# allocation; override with SBATCH_ACCOUNT=<account>), partition med (CPU batch, 72 h, 4 GB per core), no --qos (the account sets it).
# One array task = one operating-characteristics scenario through engines/exec/simulate.R.
# Submit from the checkout root, after `python scripts/make_oc_grid.py` wrote SPEC_DIR/index.txt:
#   sbatch --array=1-$(wc -l < examples/oc_full/specs/index.txt)%40 --export=ALL,SPEC_DIR=examples/oc_full/specs,OUT_DIR=/scratch/jhu/yxu70/$USER/borrowing-oc/grid_v1 skipjack/oc_array.slurm
# Results: OUT_DIR/<scenario_id>.oc.json (+ a copy of the spec); collect with scripts/collect_oc.py.
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/skipjack/env.sh"
SPEC_DIR="${SPEC_DIR:-examples/oc_full/specs}"; OUT_DIR="${OUT_DIR:-$SCRATCH/borrowing-oc/grid_v1}"
case "$SPEC_DIR" in /*) ;; *) SPEC_DIR="$PROJECT/$SPEC_DIR" ;; esac
mkdir -p "$OUT_DIR"
SID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SPEC_DIR/index.txt"); [ -n "$SID" ] || { echo "no scenario for task $SLURM_ARRAY_TASK_ID"; exit 2; }
echo "== scenario $SID (task $SLURM_ARRAY_TASK_ID)"
cp "$SPEC_DIR/$SID.spec.json" "$OUT_DIR/"
cd "$PROJECT/engines"
Rscript exec/simulate.R --spec "$SPEC_DIR/$SID.spec.json" --out "$OUT_DIR/$SID.oc.json"
rc=$?; echo "== exit $rc at $(date)"; exit $rc
