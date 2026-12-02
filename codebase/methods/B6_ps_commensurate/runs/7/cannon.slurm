#!/bin/bash
# B6 runs/7 item 4 on Cannon: 8 scenarios x 500 replicates x 5 fits, one 40-core job on the test partition.
#   from the unpacked B6_runs7/runs/7 folder: mkdir -p logs results && sbatch cannon.slurm
#SBATCH --job-name=b6_prior
#SBATCH --partition=test
#SBATCH --cpus-per-task=40
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=logs/prior_%j.out
module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
Rscript oc_prior.R 1 1 1 results/test 1 && cat results/test/*.csv      # compiles the model once (auto_write) and checks one replicate
for sc in 1 2 3 4 5 6 7 8; do
  Rscript oc_prior.R $sc 500 1 results 40; echo "== scenario $sc done $(date)"
done
