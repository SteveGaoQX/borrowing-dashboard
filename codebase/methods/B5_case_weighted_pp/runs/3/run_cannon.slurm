#!/bin/bash
# B5 runs/3 on Harvard Cannon: 60 cells of the authors' design x 2,000 data sets, one cell per core (30 cores, two
# rounds, about 2 h).   cd codebase/methods/B5_case_weighted_pp/runs/3 && mkdir -p out && sbatch run_cannon.slurm
#SBATCH -p test
#SBATCH -c 30
#SBATCH --mem=48G
#SBATCH -t 08:00:00
#SBATCH -o out/slurm_%j.log
module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1
# Figures 2 (X3 = 0) and 3 (X3 = 1): low censoring 1-28, high 43-70; text: 88, 130 (delay 50, 100 days), 172, 214 (200, 50 external)
CELLS="$(seq 1 28) $(seq 43 70) 88 130 172 214"
printf '%s\n' $CELLS | xargs -P 30 -I{} Rscript sim.R {} 2000
ls out/cell_*.csv.gz | wc -l
