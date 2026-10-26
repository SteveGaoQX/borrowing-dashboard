#!/usr/bin/env bash
# Sync this working tree to the Rockfish checkout with a tar stream over ssh (macOS ships openrsync, which does not
# interoperate with the cluster's rsync). Excludes environments and run outputs. Usage: rockfish/sync.sh [host] [dest]
set -euo pipefail
# Retired 2026-10-26 (Steve): the Rockfish checkout is now the only place where code is edited, tested and committed, and
# it pushes to GitHub itself; the laptop only pulls. Copying the laptop tree over it would overwrite that work.
if [ "${FORCE_LAPTOP_TO_ROCKFISH:-0}" != 1 ]; then
  echo "rockfish/sync.sh is retired: edit on Rockfish and push from there (rockfish/README.md). FORCE_LAPTOP_TO_ROCKFISH=1 overrides." >&2
  exit 1
fi
HERE="$(cd "$(dirname "$0")/.." && pwd)"
HOST="${1:-rockfish}"
DEST="${2:-/scratch4/yxu70/qgao13/borrowing-dashboard}"
cd "$HERE"
export COPYFILE_DISABLE=1
tar --no-xattrs -czf - \
  --exclude './.venv' --exclude './engines/renv/library' --exclude './engines/renv/staging' --exclude './engines/renv/cellar' \
  --exclude './runs' --exclude './benchmark/runs' --exclude './logs' --exclude './.pytest_cache' --exclude '__pycache__' \
  --exclude './codebase/.library' \
  --exclude '.DS_Store' --exclude './.env' . \
  | ssh -o BatchMode=yes "$HOST" "mkdir -p '$DEST' && tar --warning=no-unknown-keyword -xzf - -C '$DEST'"
echo "synced $(git -C "$HERE" rev-parse --short HEAD 2>/dev/null || echo '?') to $HOST:$DEST"
