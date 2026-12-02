#!/bin/bash
# B10 runs/5 on Harvard FASRC Cannon (R 4.5.1), all scripts in order; the CSVs land next to this file.
#   srun -p test -c 40 --mem=32G -t 01:00:00 bash run_cannon.sh 40
# Then copy the CSVs back and run summarise.py (Python >= 3.10).
set -e
N=${1:-40}
module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1
export OMP_NUM_THREADS=1
cd "$(dirname "$0")"
Rscript -e 'for (p in c("caret", "nleqslv")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, lib = Sys.getenv("R_LIBS_USER"), repos = "https://cloud.r-project.org")'
Rscript -e 'cat(R.version.string, "| SelectiveIntegrative", format(packageVersion("SelectiveIntegrative")), "| caret", format(packageVersion("caret")), "| glmnet", format(packageVersion("glmnet")), "\n")' | tee versions.txt
Rscript check_formulas.R
Rscript selection_sim.R 500 "$N"
Rscript final_se_check.R 500 "$N"
Rscript r_post.R 100
Rscript paper_variants.R 500 "$N"
echo done
