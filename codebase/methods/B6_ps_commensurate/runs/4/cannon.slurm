#!/bin/bash
# B6 runs/4 on Harvard FASRC Cannon: 8 array tasks, one per (driftOR, p_CT) scenario, 500 replicates each.
#   cd /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/B6_ps_commensurate/runs/4 && mkdir -p logs results && sbatch cannon.slurm
#SBATCH --job-name=b6_oc
#SBATCH --partition=sapphire,shared
#SBATCH --array=1-8
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/oc_%A_%a.out

module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
Rscript run.R $SLURM_ARRAY_TASK_ID 500 1 results 4 2000 $SLURM_CPUS_PER_TASK
