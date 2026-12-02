#!/bin/bash
# B2 runs/8: jk vs cjk SE, 2 cells x 20 chunks of 50 replicates = 40 tasks, one core, about 15 min each.
#SBATCH --job-name=b2_cjk
#SBATCH --partition=sapphire,shared
#SBATCH --array=0-39
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:30:00
#SBATCH --output=logs/cjk_%A_%a.out
module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
cells=(imbalanced_null imbalanced_alt); i=$SLURM_ARRAY_TASK_ID
cell=${cells[$((i / 20))]}; first=$(( (i % 20) * 50 + 1 )); last=$(( first + 49 ))
Rscript cjk_cell.R $cell $first $last
rc=$?; echo "== exit $rc at $(date)"; exit $rc
