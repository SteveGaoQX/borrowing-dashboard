#!/bin/bash
# B9 runs/1-3 on Harvard Cannon (R 4.5.1), from codebase/methods/B9_tan_two_step/runs:   bash run_cannon.sh
# One job on the test partition, 8 cores; runs/3 takes about 2-3 minutes there.
srun -p test -c 8 --mem=16G -t 00:30:00 bash -lc 'module load R/4.5.1-fasrc01 && export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1 &&
  (cd 1 && Rscript run.R) && (cd 2 && Rscript run.R) && (cd 3 && Rscript run.R 8)'
