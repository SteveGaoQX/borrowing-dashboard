#!/bin/bash
# B8 runs/6 on Cannon, one-shot setup + submit. In the unpacked bundle folder:
#   bash -l codebase/methods/B8_mem_bart/runs/6/cannon_setup.sh
set -e
ROOT=$(pwd); R6=codebase/methods/B8_mem_bart/runs/6
test -f $R6/run_acic.R || { echo "run this from the bundle root"; exit 1; }
echo "== bundle commit: $(cat COMMIT)"
mkdir -p logs $R6/results
echo "== R packages on a test node (aciccomp2016 from GitHub)"
srun -p test -c 4 --mem=8G -t 00:40:00 bash -lc "module load R/4.5.1-fasrc01 && export R_LIBS_USER=\$HOME/apps/R/4.5.1 && Rscript $ROOT/$R6/install_acic.R"
echo "== quick test: scenario 1, 2 replicates"
srun -p test -c 1 --mem=4G -t 00:20:00 bash -lc "module load R/4.5.1-fasrc01 && export R_LIBS_USER=\$HOME/apps/R/4.5.1 && cd $ROOT && Rscript $R6/run_acic.R 1 test_out 2 && head -c 300 test_out/acic_scenario_01.csv"
echo; echo "== submitting 77 tasks"
sbatch $R6/acic_cannon.slurm
squeue -u $USER | head -8
echo "== ALL DONE"
