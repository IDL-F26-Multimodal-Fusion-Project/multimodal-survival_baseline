#!/usr/bin/env bash
# Resilient CPTAC slide download runner.
#
# The 2026-10-31 slide download stalled silently for ~12h when the login node's
# tmux server was torn down (uptime confirmed the node itself never rebooted --
# only the tmux server/session was killed, likely automatic cleanup of a
# long-idle session). A process launched as a plain tmux-window child dies with
# it. This script is meant to be launched fully detached from any session
# (setsid + nohup + disown, see Usage below) so it survives that specific
# failure mode without needing tmux (or any terminal) to stay alive.
#
# It also retries each cohort's download_slides.py up to MAX_RETRIES times if
# the process itself crashes or is killed (e.g. transient network exception,
# OOM) -- defense in depth on top of the detachment fix above. download_slides.py
# resumes safely on retry (its own skip-if-complete check), so a crash mid-cohort
# costs at most one partial series re-download.
#
# Known residual risk: if the login node itself reboots (not just tmux), any
# login-node-resident process dies regardless of detachment -- nothing short of
# resubmitting after reboot survives that. This script does not address that
# case; it only fixes the tmux-server-death failure actually observed.
#
# Usage (login node only -- compute nodes have no internet; run from repo root):
#   module load StdEnv/2023 python/3.11 arrow/18.1.0 scipy-stack
#   source "$SCRATCH/venvs/idc/bin/activate"
#   setsid nohup bash scripts/cptac/run_downloads_resilient.sh \
#     < /dev/null > "$SCRATCH/cptac/logs/runner.out" 2>&1 &
#   disown -h
#
# Monitoring (unchanged from download_slides.py's own conventions):
#   tail -f $SCRATCH/cptac/logs/<cohort>_slides.out
#   wc -l $SCRATCH/cptac/logs/*_slides.tsv
#   du -sh $SCRATCH/cptac/*/slides
# Check the runner itself is alive: pgrep -af run_downloads_resilient.sh
# Check it is truly detached from any session: ps -o pid,ppid,sid,tty -p <pid>
#   (ppid should be 1, tty should be "?")

set -u
MAX_RETRIES=20
RETRY_DELAY=30

for c in luad ucec ccrcc; do
  attempt=1
  while true; do
    echo "=== $c attempt $attempt $(date) ==="
    python3 scripts/cptac/download_slides.py --cohort "$c" >> "$SCRATCH/cptac/logs/${c}_slides.out" 2>&1
    rc=$?
    echo "=== $c attempt $attempt exit=$rc $(date) ==="
    if [ "$rc" -eq 0 ]; then
      break
    fi
    if [ "$attempt" -ge "$MAX_RETRIES" ]; then
      echo "=== $c giving up after $attempt attempts (exit=$rc) ==="
      break
    fi
    attempt=$((attempt + 1))
    sleep "$RETRY_DELAY"
  done
done
echo "=== all cohorts done $(date) ==="
