#!/bin/bash
#SBATCH --job-name=bd_app
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=skipjack/logs/%x.%j.out
# Skipjack copy of rockfish/run_app.slurm (DRAFT 2026-11-13, not yet run on Skipjack): account = the PI's username (default
# allocation; override with SBATCH_ACCOUNT=<account>), partition med (CPU batch, 72 h, 4 GB per core), no --qos (the account sets it).
# The dashboard (Shiny) on a compute node, to check the pages from the laptop through an ssh tunnel:
#   sbatch skipjack/run_app.slurm              the node and port are printed in skipjack/logs/bd_app.<job>.out
#   ssh -N -L 8777:<node>:8766 skipjack         on the laptop, then open http://localhost:8777
#   scancel <job>                               when done (the time limit stops it after 4 h)
# There is no .env here, so every configuration runs on this node rather than as separate Slurm jobs; the planning agent
# needs a Claude login or a Gemini key, which this node does not have: use "Use the example plan" on the Plan page.
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/skipjack/env.sh"
cd "$PROJECT"
PORT="${APP_PORT:-8766}"
echo "== dashboard on $(hostname):$PORT  (laptop: ssh -N -L 8777:$(hostname):$PORT skipjack, then http://localhost:8777)"
exec .venv/bin/shiny run --host 0.0.0.0 --port "$PORT" dynborrow.app.app:app
