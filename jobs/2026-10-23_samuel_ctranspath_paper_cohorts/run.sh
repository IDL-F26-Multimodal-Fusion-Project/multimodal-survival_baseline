#!/bin/bash
# Usage: bash jobs/2026-10-23_samuel_ctranspath_paper_cohorts/run.sh <cohort> <n_tasks>
#   cohort:   blca | brca | coadread | hnsc | stad   (SurvPath paper cohorts)
#   n_tasks:  number of SLURM array tasks (shards). Do not pass --shard/--num-shards
#             yourself -- embed_slides.py reads SLURM_ARRAY_TASK_ID / SLURM_ARRAY_TASK_COUNT.
# Re-running for the same cohort is safe: finished slides (an existing .pt) are skipped.
#
# Submitted job IDs:
#   blca      17 tasks: 6889440
#   brca      38 tasks: 6889444
#   coadread  12 tasks: 6889446
#   hnsc      17 tasks: 6889447
#   stad      14 tasks: 6889483
#   (all on rpp-uanazodo, 2026-10-23 ~13:04 Eastern)
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
source scripts/narval/env.sh
PROJ="$(pwd)"   # paths.env may point PROJ at another clone; this worktree's code is what runs
# GPU jobs go to the RAC allocation (higher priority); paths.env's SLURM_ACCOUNT (def-uanazodo-ab)
# has no rpp CPU counterpart, so CPU jobs (verify_features) still use $SLURM_ACCOUNT.
GPU_ACCOUNT="${GPU_ACCOUNT:-rpp-uanazodo}"

COHORT="${1:?usage: run.sh <cohort> <n_tasks>}"
N_TASKS="${2:?usage: run.sh <cohort> <n_tasks>}"

SLIDES="$SLIDES_ROOT/tcga_$COHORT/slides"
if ! find "$SLIDES" -name "*.svs" -print -quit 2>/dev/null | grep -q .; then
  echo "No .svs files found under $SLIDES -- refusing to submit." >&2
  exit 1
fi

# gpu.sbatch already runs "python", so pass only the script and its options.
# Job name <cohort>-ctranspath matches the log pattern scripts/verify_features.py scans.
sbatch --account="$GPU_ACCOUNT" --array="0-$((N_TASKS - 1))" --time=02:00:00 \
  --job-name="${COHORT}-ctranspath" slurm/gpu.sbatch \
  wsi_pipeline/tile_embed/embed_slides.py --slides-dir "$SLIDES" \
  --out-dir "$FEATURES_ROOT/ctranspath/pt_files" --encoder ctranspath
