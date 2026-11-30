#!/bin/bash
# First look at Skipjack, read-only: what skipjack/env.sh and install_env.slurm assume, checked on the real cluster.
# Run once on a login node after the first login (it only lists and prints; it installs, writes and submits nothing):
#   bash skipjack/check_site.sh 2>&1 | tee ~/skipjack_site_check.txt
# Light enough for a login node (listings and a few HTTPS HEAD requests). PI defaults to yxu70: SKJ_PI=<username> to change.
PI="${SKJ_PI:-yxu70}"
line() { printf '\n== %s\n' "$*"; }
line "who / where";   echo "user $(id -un)  groups: $(id -Gn)  host $(hostname)"; grep -E '^(NAME|VERSION)=' /etc/os-release
line "accounts I can submit with (want: $PI)"
sacctmgr -n -P show assoc user="$(id -un)" format=Account,Partition,QOS 2>&1 | head -20
line "partitions";    sinfo -s 2>&1 | head -30
line "med / agentic limits"
for p in med agentic; do scontrol show partition "$p" 2>/dev/null | grep -oE '(MaxTime|DefMemPerCPU|MaxMemPerCPU|AllowAccounts|OverSubscribe)=[^ ]+' | tr '\n' ' '; echo " <- $p"; done
line "storage"
for d in "$HOME" "/scratch/jhu/$PI" "/scratch/jhu/$PI/$(id -un)" "$HOME/scratch_$PI" "$HOME/projects_$PI"; do
  if [ -e "$d" ]; then printf '%-40s %s\n' "$d" "$(ls -ld "$d" | awk '{print $1, $3, $4}')"; else printf '%-40s missing\n' "$d"; fi
done
df -h "$HOME" "/scratch/jhu/$PI" 2>/dev/null
ls /apps/helpers 2>/dev/null | head -30
for q in quotas.py myquota; do command -v "$q" >/dev/null && { echo "-- $q"; "$q" 2>&1 | head -20; }; done
line "modules (names only; what install_env.slurm could use instead of its own conda env)"
if type module >/dev/null 2>&1 || { [ -r /etc/profile.d/lmod.sh ] && source /etc/profile.d/lmod.sh; }; then
  module -t avail 2>&1 | grep -iE '^(r|anaconda|miniconda|miniforge|mamba|conda|gcc|gcccore|gfbf|foss|cmake|python|jags|openblas)([/-]|$)' | sort -u | head -60
else echo "no module command"; fi
line "compilers and tools already on PATH"
for t in gcc g++ gfortran make cmake git curl python3 R conda micromamba uv; do printf '%-10s %s\n' "$t" "$(command -v $t 2>/dev/null || echo -)"; done
gcc --version 2>/dev/null | head -1
line "internet from this node (HTTP status of a 1-byte GET)"
for u in https://conda.anaconda.org/conda-forge/linux-64/repodata.json https://micro.mamba.pm/api/micromamba/linux-64/latest \
         https://cloud.r-project.org/src/contrib/PACKAGES https://github.com https://astral.sh/uv/0.13.5/install.sh \
         https://stan-dev.r-universe.dev https://pypi.org/simple/; do
  printf '%-75s %s\n' "$u" "$(curl -sL -r 0-0 -o /dev/null -w '%{http_code}' --max-time 15 "$u" 2>/dev/null || echo fail)"
done
line "compute nodes: run the same internet test inside a job, e.g."
echo "  srun -A $PI -p med -t 00:05:00 -c 1 --mem=1G bash skipjack/check_site.sh 2>&1 | sed -n '/internet/,\$p'"
