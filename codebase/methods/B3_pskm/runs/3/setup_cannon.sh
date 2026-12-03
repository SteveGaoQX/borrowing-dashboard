#!/bin/bash
# B3 on Cannon (R 4.5.1), from codebase/methods/B3_pskm/runs/3:   bash setup_cannon.sh
# 1. on a test node: install psrwe into the user library if missing, then truth.R, runs/1 and runs/2 (about 8 min);
# 2. submit runs/3 (run_cannon.slurm); then python3 summarise.py.
set -e
mkdir -p logs results
srun -p test -c 4 --mem=8G -t 00:59:00 bash -lc 'module load R/4.5.1-fasrc01 && export R_LIBS_USER=$HOME/apps/R/4.5.1 &&
  Rscript -e "if (!requireNamespace(\"psrwe\", quietly = TRUE)) install.packages(\"psrwe\", repos = \"https://cloud.r-project.org\", lib = Sys.getenv(\"R_LIBS_USER\"), Ncpus = 4); cat(\"psrwe\", format(packageVersion(\"psrwe\")), R.version.string, \"\n\")" &&
  Rscript truth.R && (cd ../1 && Rscript run.R) && (cd ../2 && Rscript run.R)'
sbatch run_cannon.slurm
squeue -u $USER
