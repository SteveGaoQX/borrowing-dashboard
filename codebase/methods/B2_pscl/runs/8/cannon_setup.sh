#!/bin/bash
# B2 runs/8 on Cannon. In the unpacked folder: bash -l cannon_setup.sh
set -e
test -f cjk_cell.R || { echo "run this from the B2_runs8 folder"; exit 1; }
mkdir -p logs results
test -f cells/imbalanced_null.reps.csv || { echo "copy cells/*.reps.csv from gen.py here first"; exit 1; }
echo "== R packages (psrwe 3.2-2) on a test node"
srun -p test -c 4 --mem=16G -t 01:30:00 bash -lc "module load R/4.5.1-fasrc01 cmake && export R_LIBS_USER=\$HOME/apps/R/4.5.1 && Rscript $(pwd)/install_r.R"
echo "== quick test: 1 replicate"
srun -p test -c 1 --mem=4G -t 00:20:00 bash -lc "module load R/4.5.1-fasrc01 && export R_LIBS_USER=\$HOME/apps/R/4.5.1 && cd $(pwd) && Rscript cjk_cell.R imbalanced_null 1 1 && cat results/imbalanced_null_0001-0001.csv && rm results/imbalanced_null_0001-0001.csv"
echo "== submitting 40 tasks"
sbatch cannon.slurm
squeue -u $USER | head -12
echo "== ALL DONE"
