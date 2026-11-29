#!/bin/bash
# One-shot setup + submit for B6 runs/4 on Cannon. Run with: bash -l cannon_setup.sh
set -e
cd /n/holylabs/LABS/rongma_lab/Lab/sijiazhu/B6_ps_commensurate/runs/4
mkdir -p logs results
echo "== installing psBayesborrow 1.1.0 on a test node (20-40 minutes; needs cmake for RcppParallel; rstan compiles the package's Stan models) =="
srun -p test -c 4 --mem=16G -t 01:30:00 bash -lc 'module load R/4.5.1-fasrc01 cmake && export R_LIBS_USER=$HOME/apps/R/4.5.1 && Rscript install_b6.R'
echo "== quick test: scenario 1, 2 replicates =="
srun -p test -c 2 --mem=4G -t 00:20:00 bash -lc 'module load R/4.5.1-fasrc01 cmake && export R_LIBS_USER=$HOME/apps/R/4.5.1 && Rscript run.R 1 2 1 test_out 2 1000 2 && ls test_out'
echo "== submitting B6 runs/4 (8 tasks) =="
sbatch cannon.slurm
squeue -u $USER | head -12
echo "== ALL DONE =="
