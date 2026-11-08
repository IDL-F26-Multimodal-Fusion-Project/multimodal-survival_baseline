#!/bin/bash
# Smoke test before a wave: pytest + 1 epoch of fold 0, seed 1, for each config, written to
# $SCRATCH/survext_smoke/<tag> (never $RESULTS_ROOT, so run_batch cannot mistake it for a
# finished run). Usage: sbatch ... slurm/gpu.sbatch is not used; this is a bash job:
#   sbatch --account=rpp-uanazodo --gpus-per-node=a100:1 --cpus-per-task=12 --mem=64G \
#     --time=00:45:00 --output=slurm_logs/%x_%j.out --job-name=smoke-w0 \
#     jobs/survext/smoke.sh <tag> <cohort> <config.yaml>...
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source scripts/narval/env.sh
TAG="$1"; COHORT="$2"; shift 2
OUT="$SCRATCH/survext_smoke/$TAG"
if [ -e "$OUT" ]; then echo "$OUT exists; pick a new tag" >&2; exit 1; fi
python -m pytest -q tests/test_survext.py
python -m survext.train.run_batch --configs "$@" --cohort "$COHORT" --seeds 1 --folds 0 \
  --results_root "$OUT" --set epochs=${EPOCHS:-1}
