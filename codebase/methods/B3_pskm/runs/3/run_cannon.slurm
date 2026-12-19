#!/bin/bash
# B3 runs/3 on Cannon's test partition, one job: 420 chunks (14 configurations x 30 x 100 replicates) and the 6
# fast-jackknife checks, 48 at a time.   sbatch run_cannon.slurm      (from this folder; about 1.5-2 h)
#SBATCH --job-name=b3_runs5
#SBATCH --partition=test
#SBATCH --cpus-per-task=48
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=logs/b3_runs5_%j.out
module load R/4.5.1-fasrc01
export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"; mkdir -p logs results
task() {
  t=$1
  if [ $t -le 420 ]; then Rscript sim.R $(( (t - 1) / 30 + 1 )) $(( (t - 1) % 30 + 1 )) 100
  else checks=(2 5 6 10 11 13); Rscript check_fastjk.R ${checks[$((t - 421))]}; fi > logs/task_$t.out 2>&1
}
export -f task
{ seq 421 426; seq 1 420; } | xargs -P 48 -I{} bash -c 'task {}'     # the six long checks first
echo "done: $(ls results/*_c*.csv | wc -l) of 420 chunks, $(ls results/check_*.csv | wc -l) of 6 checks"
