#!/bin/bash
# B1 runs/1-4 on Cannon's test partition, one job (from codebase/methods/B1_ps_pp/runs/4):   sbatch run_cannon.slurm
# runs/1-3 alongside runs/4: 480 chunks (16 configurations x 30 x 100 replicates), check_fast.R and ps_squares.R
# (Scenario I, 8 configurations); about 1 h, then summarise.py.
#SBATCH --job-name=b1_runs
#SBATCH --partition=test
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=logs/b1_%j.out
module load R/4.5.1-fasrc01 python
export R_LIBS_USER=$HOME/apps/R/4.5.1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"; mkdir -p logs results
(cd ../1 && Rscript run.R > ../4/logs/runs1.log 2>&1) &
(cd ../2 && Rscript run.R > ../4/logs/runs2.log 2>&1) &
(cd ../3 && Rscript run.R > ../4/logs/runs3.log 2>&1) &
task() {
  t=$1
  if [ $t -le 480 ]; then Rscript sim.R $(( (t - 1) / 30 + 1 )) $(( (t - 1) % 30 + 1 )) 100
  elif [ $t -eq 481 ]; then Rscript check_fast.R; else Rscript ps_squares.R $(( t < 486 ? t - 481 : t - 477 )); fi > logs/task_$t.out 2>&1
}
export -f task
{ seq 481 489; seq 1 480; } | xargs -P 29 -I{} bash -c 'task {}'
wait
python3 summarise.py
for k in 1 2 3; do python3 -c "import json; a = json.load(open('../$k/actual.json')); print('runs/$k', a['n_passed'], '/', a['n_checks'], a['verdict'])"; done
