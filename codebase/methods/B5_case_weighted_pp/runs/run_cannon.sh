#!/bin/bash
# B5 runs on Harvard Cannon (R 4.5.1), from codebase/methods/B5_case_weighted_pp/runs:
#   bash setup_cannon.sh                                     (once: ks, hesim, pracma)
#   cd 3 && mkdir -p out && sbatch run_cannon.slurm && cd ..  (runs/3 data sets: 30 cores, about 2 h)
#   bash run_cannon.sh                                       (runs/1 and runs/2, then runs/3/run.R once out/ has 60 files)
srun -p test -c 1 --mem=4G -t 00:30:00 bash -lc 'module load R/4.5.1-fasrc01 && export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1 &&
  (cd 1 && Rscript run.R) && (cd 2 && Rscript run.R) && (cd 3 && Rscript run.R)'
