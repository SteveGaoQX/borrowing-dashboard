#!/usr/bin/env bash
# Time-Machine-style snapshots of the scratch4 project area into the user's home directory on Rockfish.
# Source of truth: /scratch4/yxu70/qgao13 (project checkout, job folders, simulation outputs). Each run creates
# ~/backups/scratch4-qgao13/<YYYYmmdd-HHMM>/ with unchanged files hard-linked to the previous snapshot (rsync --link-dest),
# updates the 'latest' symlink and keeps the newest $KEEP snapshots. Rebuildable bulk (renv library and cache, CmdStan)
# is excluded so a snapshot costs tens of MB, not GB. Usage: backup.sh [KEEP]
set -euo pipefail
SRC=/scratch4/yxu70/qgao13
DEST_ROOT=${BACKUP_ROOT:-$HOME/backups/scratch4-qgao13}
KEEP=${1:-14}
STAMP=$(date +%Y%m%d-%H%M)
mkdir -p "$DEST_ROOT"
PREV=$(ls -1d "$DEST_ROOT"/20* 2>/dev/null | sort | tail -1 || true)
LINK=(); [ -n "$PREV" ] && LINK=(--link-dest="$PREV")
rsync -a --delete "${LINK[@]}" \
  --exclude 'renv-cache/' --exclude 'borrowing-dashboard/engines/renv/library/' --exclude 'borrowing-dashboard/engines/renv/staging/' \
  --exclude 'cmdstan/' --exclude '*.rds' --exclude '__pycache__/' \
  "$SRC/" "$DEST_ROOT/$STAMP/"
ln -sfn "$DEST_ROOT/$STAMP" "$DEST_ROOT/latest"
# prune
ls -1d "$DEST_ROOT"/20* | sort | head -n -"$KEEP" | xargs -r rm -rf
echo "snapshot $STAMP: $(du -sh "$DEST_ROOT/$STAMP" | cut -f1) (apparent), total $(du -sh "$DEST_ROOT" | cut -f1); kept $(ls -1d "$DEST_ROOT"/20* | wc -l) snapshots"
