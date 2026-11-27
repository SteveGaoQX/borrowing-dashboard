#!/bin/bash
# B10 runs/4, Figure 1 on Harvard FASRC Cannon: 15 array tasks, one per (setting, N0) cell, 500 replicates each.
#   cd /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/b10_sim/runs4 && sbatch fig1_cannon.slurm
# Results land in results/ next to this file; summarise afterwards with summarise_figure1.R.
#SBATCH --job-name=b10_fig1
#SBATCH --partition=sapphire,shared
#SBATCH --array=1-15
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/fig1_%A_%a.out

module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
B10_CELL=$SLURM_ARRAY_TASK_ID Rscript run_figure1.R 500 $SLURM_CPUS_PER_TASK
