#!/bin/bash
# Usage: bash jobs/2026-10-22_samuel_tcga_extract/run.sh <cohort> <encoder> <n_tasks>
#   cohort:   luad | kirc | ucec
#   encoder:  uni | resnet50
#   n_tasks:  number of SLURM array tasks (shards). Do not pass --shard/--num-shards
#             yourself -- embed_slides.py reads SLURM_ARRAY_TASK_ID / SLURM_ARRAY_TASK_COUNT.
# Re-running for the same cohort/encoder is safe: finished slides (an existing .pt) are skipped.
#
# Submitted job IDs:
#   luad  uni      18 tasks: 6779278
#   kirc  uni      18 tasks: 6779303
#   ucec  uni      30 tasks: 6779310
#   luad  resnet50  9 tasks: 6779315
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
source scripts/narval/env.sh

COHORT="${1:?usage: run.sh <cohort> <encoder> <n_tasks>}"
ENCODER="${2:?usage: run.sh <cohort> <encoder> <n_tasks>}"
N_TASKS="${3:?usage: run.sh <cohort> <encoder> <n_tasks>}"

SLIDES="$SLIDES_ROOT/tcga_$COHORT/slides"
if ! find "$SLIDES" -name "*.svs" -print -quit 2>/dev/null | grep -q .; then
  echo "No .svs files found under $SLIDES -- refusing to submit." >&2
  exit 1
fi

ARGS=(--slides-dir "$SLIDES" --out-dir "$FEATURES_ROOT/$ENCODER/pt_files" --encoder "$ENCODER")
if [ "$ENCODER" = "resnet50" ]; then
  ARGS+=(--weights "$SCRATCH/idl_shared/weights/resnet50_imagenet.pth")
fi

# gpu.sbatch already runs "python", so pass only the script and its options
sbatch --account="$SLURM_ACCOUNT" --array="0-$((N_TASKS - 1))" --time=03:00:00 \
  --job-name="${COHORT}-${ENCODER}" slurm/gpu.sbatch \
  wsi_pipeline/tile_embed/embed_slides.py "${ARGS[@]}"
