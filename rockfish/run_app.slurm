#!/bin/bash
#SBATCH --job-name=bd_app
#SBATCH --account=yxu70
#SBATCH --partition=shared
#SBATCH --qos=normal
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=rockfish/logs/%x.%j.out
# The dashboard (Shiny) on a compute node, to check the pages from the laptop through an ssh tunnel:
#   sbatch rockfish/run_app.slurm              the node and port are printed in rockfish/logs/bd_app.<job>.out
#   ssh -N -L 8777:<node>:8766 rockfish         on the laptop, then open http://localhost:8777
#   scancel <job>                               when done (the time limit stops it after 4 h)
# There is no .env here, so every configuration runs on this node rather than as separate Slurm jobs; the planning agent
# needs a Claude login or a Gemini key, which this node does not have: use "Use the example plan" on the Plan page.
set -uo pipefail
source "${SLURM_SUBMIT_DIR:-$(pwd)}/rockfish/env.sh"
cd "$PROJECT"
PORT="${APP_PORT:-8766}"
echo "== dashboard on $(hostname):$PORT  (laptop: ssh -N -L 8777:$(hostname):$PORT rockfish, then http://localhost:8777)"
exec .venv/bin/shiny run --host 0.0.0.0 --port "$PORT" dynborrow.app.app:app
