#!/bin/bash
# B8 on Harvard FASRC Cannon (R 4.5.1): runs/1, 3, 4, 5 and the summaries of runs/2 and runs/6 (their simulations
# ran on Cannon already: fig1_cannon.slurm, acic_cannon.slurm).
#   srun -p test -c 20 --mem=32G -t 01:00:00 bash runs/run_cannon.sh      (from codebase/methods/B8_mem_bart)
module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 B8_CORES=${SLURM_CPUS_PER_TASK:-20}
cd "$(dirname "$0")"
Rscript 2/install_b8.R
for r in 1 3 4 5; do echo "== runs/$r"; (cd $r && Rscript run.R); done     # runs/3 is expected not to pass
echo "== runs/2"; Rscript 2/summarise_figure1.R 1000
echo "== runs/6"; (cd 6 && Rscript summarise_acic.R)
echo done
