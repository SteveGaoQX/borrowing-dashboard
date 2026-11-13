#!/bin/bash
#SBATCH --job-name=bd_ocb
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=skipjack/logs/%x.%A_%a.out
# Skipjack copy of rockfish/oc_bundle.slurm (DRAFT 2026-11-13, not yet run on Skipjack): account = the PI's username (default
# allocation; override with SBATCH_ACCOUNT=<account>), partition med (CPU batch, 72 h, 4 GB per core), no --qos (the account sets it).
# One array task = PER_TASK consecutive scenarios of a spec bundle (SPECS: one spec per line, written by
# scripts/make_oc_grid_continuous.py) through engines/exec/simulate.R. The results stay on the node until the task ends
# and leave as ONE tarball, OUT_DIR/task_<k>.tar.gz: Rockfish's group quota counted files (Skipjack's file limit is not known yet), and a grid of 200 scenarios
# would otherwise add several hundred. Collect with scripts/collect_oc.py. Submit from the checkout root:
#   N=$(( ($(wc -l < SPECS) + 3) / 4 ))
#   sbatch --array=1-$N%60 --export=ALL,SPECS=<specs.jsonl>,OUT_DIR=/scratch/jhu/yxu70/$USER/borrowing-oc/<grid>,PER_TASK=4[,MAP_CACHE=<rds>] skipjack/oc_bundle.slurm
# MAP_CACHE: the MAP priors of a fixed-history grid prefit once by engines/exec/prefit_map.R (docs/design/OC_CONTINUOUS.md).
# REPS_OUT=1: also keep each scenario's per-replicate numbers (<scenario>.reps.csv.gz) in the task tarball.
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/skipjack/env.sh"
: "${SPECS:?set SPECS=<spec bundle .jsonl>}" "${OUT_DIR:?set OUT_DIR=<result folder>}"
PER_TASK="${PER_TASK:-4}"
case "$SPECS" in /*) ;; *) SPECS="$PROJECT/$SPECS" ;; esac
mkdir -p "$OUT_DIR"
WORK="${TMPDIR:-/tmp}/bd_oc_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"; mkdir -p "$WORK"; trap 'rm -rf "$WORK"' EXIT
first=$(( (SLURM_ARRAY_TASK_ID - 1) * PER_TASK + 1 )); last=$(( first + PER_TASK - 1 ))
cd "$PROJECT/engines"
rc=0
for line in $(seq "$first" "$last"); do
  spec=$(sed -n "${line}p" "$SPECS"); [ -n "$spec" ] || break
  sid=$(printf '%s' "$spec" | sed -E 's/^\{"scenario_id":"([^"]+)".*/\1/')
  printf '%s\n' "$spec" > "$WORK/$sid.spec.json"
  echo "== scenario $sid (line $line, task $SLURM_ARRAY_TASK_ID) at $(date '+%T')"
  reps_out=(); [ "${REPS_OUT:-0}" = 1 ] && reps_out=(--reps-out "$WORK/$sid.reps.csv.gz")
  Rscript exec/simulate.R --spec "$WORK/$sid.spec.json" --out "$WORK/$sid.oc.json" ${MAP_CACHE:+--map-cache "$MAP_CACHE"} "${reps_out[@]}" || rc=1
done
results=$(cd "$WORK" && ls *.oc.json *.reps.csv.gz 2>/dev/null)
if [ -z "$(cd "$WORK" && ls *.oc.json 2>/dev/null)" ]; then
  rc=1
elif ! { tar -czf "$OUT_DIR/.task_${SLURM_ARRAY_TASK_ID}.tar.gz.part" -C "$WORK" $results &&
         mv "$OUT_DIR/.task_${SLURM_ARRAY_TASK_ID}.tar.gz.part" "$OUT_DIR/task_${SLURM_ARRAY_TASK_ID}.tar.gz"; }; then
  rm -f "$OUT_DIR/.task_${SLURM_ARRAY_TASK_ID}.tar.gz.part"   # published atomically: a task_*.tar.gz is always complete
  # e.g. the file quota is full: keep the results in the home directory (a separate quota) rather than lose them
  rc=1; FB="$HOME/bd_oc_fallback/$(basename "$OUT_DIR")"; mkdir -p "$FB" && tar -czf "$FB/task_${SLURM_ARRAY_TASK_ID}.tar.gz" -C "$WORK" $results && echo "== results saved to $FB"
fi
echo "== exit $rc at $(date)"; exit $rc
