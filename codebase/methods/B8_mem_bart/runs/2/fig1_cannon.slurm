#!/bin/bash
# B8 runs/2, Figure 1 on Harvard FASRC Cannon: 33 array tasks, one per (paper scenario, delta) cell, 1,000 replicates each.
#   cd /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/B8_mem_bart/runs/2 && mkdir -p logs && sbatch fig1_cannon.slurm
#SBATCH --job-name=b8_fig1
#SBATCH --partition=sapphire,shared
#SBATCH --array=1-33
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/fig1_%A_%a.out

module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1
export OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
B8_CELL=$SLURM_ARRAY_TASK_ID Rscript run_figure1.R 1000 $SLURM_CPUS_PER_TASK
