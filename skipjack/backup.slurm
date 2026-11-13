#!/bin/bash
#SBATCH --job-name=bd_backup
#SBATCH --account=yxu70
#SBATCH --partition=med
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=skipjack/logs/%x.%j.out
# Skipjack copy of rockfish/backup.slurm (DRAFT 2026-11-13, not yet run on Skipjack): account = the PI's username (default
# allocation; override with SBATCH_ACCOUNT=<account>), partition med (CPU batch, 72 h, 4 GB per core), no --qos (the account sets it).
# Daily snapshot of this user's Skipjack scratch folder ($SCRATCH) into ~/backups (rockfish/backup.sh, same rsync
# --link-dest snapshots); re-submits itself for tomorrow. Whether Skipjack allows scrontab is not known; until then the job chains itself.
# The checkout itself lives in the home directory on Skipjack, so it needs no snapshot here. Submit from the checkout root; stop with: scancel -n bd_backup
set -uo pipefail
PROJECT="${PROJECT:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# Not `source skipjack/env.sh`: it runs `module purge`, and on Rockfish sbatch from such a shell failed (Slurm config lookup).
SCRATCH="${DYNBORROW_SCRATCH:-/scratch/jhu/${SKJ_PI:-yxu70}/$USER}"
BACKUP_SRC="$SCRATCH" BACKUP_ROOT="$HOME/backups/skipjack-scratch-$USER" bash "$PROJECT/rockfish/backup.sh" 14
cd "$PROJECT" && sbatch --quiet --begin=now+24hours skipjack/backup.slurm && echo "next backup queued for tomorrow"
