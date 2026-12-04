#!/bin/bash
# B1 on Cannon (R 4.5.1), from codebase/methods/B1_ps_pp/runs/4:   bash setup_cannon.sh
# 1. on a test node: install beastt 0.0.3, testthat and distributional into the user library if missing (beastt compiles
#    two Stan models, about 15 min), then truth.R; 2. submit run_cannon.slurm.
set -e
mkdir -p logs results
srun -p test -c 8 --mem=16G -t 01:00:00 bash -lc 'module load R/4.5.1-fasrc01 && export R_LIBS_USER=$HOME/apps/R/4.5.1 &&
  Rscript -e "for (p in c(\"testthat\", \"distributional\", \"beastt\")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = \"https://cloud.r-project.org\", lib = Sys.getenv(\"R_LIBS_USER\"), Ncpus = 8); for (p in c(\"psrwe\", \"beastt\", \"rstan\", \"testthat\")) cat(p, format(packageVersion(p)), \"\n\")" &&
  Rscript truth.R'
sbatch run_cannon.slurm
