#!/bin/bash
# B8 runs/6 on Harvard FASRC Cannon: 77 array tasks, one per ACIC 2016 scenario, 50 replicates each (delta = 0).
# Submitted by cannon_setup.sh from the bundle root; results in codebase/methods/B8_mem_bart/runs/6/results/.
#SBATCH --job-name=b8_acic
#SBATCH --partition=sapphire,shared
#SBATCH --array=1-77
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/acic_%A_%a.out

module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
Rscript codebase/methods/B8_mem_bart/runs/6/run_acic.R "$SLURM_ARRAY_TASK_ID" codebase/methods/B8_mem_bart/runs/6/results 50
rc=$?; echo "== exit $rc at $(date)"; exit $rc
