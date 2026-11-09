#!/usr/bin/env bash
# Detached, retrying runner for download_s5cmd.py: LUAD, then UCEC, then CCRCC.
# Extra arguments are passed through (e.g. --all_slides). With ALSO_RNA=1 the CPTAC RNA
# (download_rna.py, ~4 GB, md5-checked) is fetched first.
# Launch from the repo root on a login node, detached from any terminal:
#   setsid nohup bash scripts/cptac/run_s5cmd_downloads.sh \
#     < /dev/null > "$SCRATCH/cptac/logs/s5cmd_runner.out" 2>&1 &
# Monitor:
#   tail -f $SCRATCH/cptac/logs/s5cmd_runner.out
#   du -sh $SCRATCH/cptac/*/slides
#   pgrep -af run_s5cmd_downloads.sh
set -u
module load StdEnv/2023 python/3.11 arrow/18.1.0 scipy-stack
source "$SCRATCH/venvs/idc/bin/activate"
MAX_RETRIES=20
if [ "${ALSO_RNA:-0}" = 1 ]; then
  for attempt in 1 2 3; do python3 scripts/cptac/download_rna.py --cohort all && break; sleep 30; done
fi
for c in luad ucec ccrcc; do
  for attempt in $(seq 1 "$MAX_RETRIES"); do
    echo "=== $c attempt $attempt $(date) ==="
    python3 scripts/cptac/download_s5cmd.py --cohort "$c" "$@" && break
    echo "=== $c attempt $attempt failed $(date); retrying in 30 s ==="
    sleep 30
  done
done
echo "=== all cohorts done $(date) ==="
