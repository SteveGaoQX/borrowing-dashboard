#!/bin/bash
#SBATCH --job-name=bd_backup
#SBATCH --account=yxu70
#SBATCH --partition=shared
#SBATCH --qos=normal
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=/scratch4/yxu70/qgao13/borrowing-dashboard/rockfish/logs/%x.%j.out
# Daily snapshot of /scratch4/yxu70/qgao13 into ~/backups (see backup.sh); re-submits itself for tomorrow.
# scrontab is disabled on this cluster, so the job chains itself. Stop the chain with: scancel -n bd_backup
set -uo pipefail
PROJECT=/scratch4/yxu70/qgao13/borrowing-dashboard
bash "$PROJECT/rockfish/backup.sh" 14
cd "$PROJECT" && sbatch --quiet --begin=now+24hours rockfish/backup.slurm && echo "next backup queued for tomorrow"
