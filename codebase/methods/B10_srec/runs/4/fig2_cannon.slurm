#!/bin/bash
# B10 runs/4, Figure 2 on Harvard FASRC Cannon: 480 array tasks = 15 (setting, N0) cells x 32 chunks of 16 replicates,
# each replicate with a B = 50 bootstrap (51 srEC_Surv fits). About 30 minutes per task.
#   cd /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/b10_sim/runs4 && mkdir -p logs && sbatch fig2_cannon.slurm
# Results land in results_fig2/ next to this file; merge them with consolidate_figure2.R, then summarise with
# summarise_figure2.R.
#SBATCH --job-name=b10_fig2
#SBATCH --partition=sapphire,shared
#SBATCH --array=1-480
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/fig2_%A_%a.out

module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
B10_TASK=$SLURM_ARRAY_TASK_ID Rscript run_figure2.R 500 $SLURM_CPUS_PER_TASK 50
