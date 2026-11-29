#!/bin/bash
# One-shot setup + submit on Cannon. In the unpacked bundle folder: bash -l examples/oc_full/covariate_calib_v1/low_odds/cannon_setup.sh
set -e
ROOT=$(pwd); test -f scripts/calibrate_oc_covariate_low_odds.py || { echo "run this from the bundle root"; exit 1; }
echo "== bundle commit: $(cat COMMIT)"
mkdir -p logs results
echo "# stub: Cannon uses R_LIBS_USER, not the project's renv library" > engines/renv/activate.R
echo "== Python: numpy + pandas in \$HOME/apps/venv_b4"
module load python
[ -x "$HOME/apps/venv_b4/bin/python" ] || python -m venv "$HOME/apps/venv_b4"
"$HOME/apps/venv_b4/bin/python" -m pip install -q --upgrade pip numpy pandas
echo "== R packages (SAMprior 3.0.0, RBesT 1.12.0, MatchIt 4.8.1) on a test node; RBesT compiles Stan models if it is missing (20-40 min)"
srun -p test -c 4 --mem=16G -t 01:30:00 bash -lc "module load R/4.5.1-fasrc01 cmake && export R_LIBS_USER=\$HOME/apps/R/4.5.1 && Rscript $ROOT/examples/oc_full/covariate_calib_v1/low_odds/install_r.R"
echo "== quick test: task 0 with 2 replicates"
srun -p test -c 1 --mem=4G -t 00:20:00 bash -lc "module load R/4.5.1-fasrc01 && source \$HOME/apps/venv_b4/bin/activate && export R_LIBS_USER=\$HOME/apps/R/4.5.1 PYTHONPATH=$ROOT/src && cd $ROOT && python scripts/calibrate_oc_covariate_low_odds.py run 0 test_out 2 && ls test_out"
echo "== submitting 40 tasks"
sbatch examples/oc_full/covariate_calib_v1/low_odds/cannon.slurm
squeue -u $USER | head -12
echo "== ALL DONE"
