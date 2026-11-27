#!/bin/bash
# One-shot setup + submit for B8 runs/2 on Cannon. Run with: bash -l cannon_setup.sh
set -e
cd /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/B8_mem_bart/runs/2
mkdir -p logs results
echo "== installing borrowr + BART on a test node (a few minutes) =="
srun -p test -c 4 --mem=8G -t 00:40:00 bash -lc 'module load R/4.5.1-fasrc01 && export R_LIBS_USER=$HOME/apps/R/4.5.1 && Rscript install_b8.R'
echo "== submitting B8 Figure 1 (33 tasks) =="
sbatch fig1_cannon.slurm
echo "== your jobs =="
squeue -u $USER | head -8
echo "== B10 cells finished (15 = all done) =="
ls /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/b10_sim/runs4/results/*reps500.rds 2>/dev/null | wc -l
echo "== ALL DONE =="
