#!/bin/bash
# PS_SAM continuous, default trim and vague component, prior odds 0.003-0.0001: 40 array tasks (20 calibration + 20
# validation scenarios of examples/oc_full/covariate_calib_v1), 2,000 replicates each, one core, about 30 min each.
# Submitted by cannon_setup.sh from the bundle root; results in results/, logs in logs/.
#SBATCH --job-name=b4_lowodds
#SBATCH --partition=sapphire,shared
#SBATCH --array=0-39
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --output=logs/lowodds_%A_%a.out

module load R/4.5.1-fasrc01
source "$HOME/apps/venv_b4/bin/activate"
export R_LIBS_USER=$HOME/apps/R/4.5.1 PYTHONPATH="$SLURM_SUBMIT_DIR/src" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
python scripts/calibrate_oc_covariate_low_odds.py run "$SLURM_ARRAY_TASK_ID" results 2000
rc=$?; echo "== exit $rc at $(date)"; exit $rc
