#!/bin/bash
# Patch + feature extraction (CTransPath and UNI in one pass) for all slides, split into 40 chunks.
# Submit from the repo root:   sbatch wsi_pipeline/slurm/extract_features.sbatch
# Pilot first (one chunk):     sbatch --array=0 wsi_pipeline/slurm/extract_features.sbatch
# Re-submitting is safe: finished slides are skipped.
#SBATCH --job-name=survpath_feats
#SBATCH --account=def-uanazodo-ab
#SBATCH --gpus-per-node=a100:1
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --array=0-39
#SBATCH --output=slurm_logs/%x_%A_%a.out
set -euo pipefail

cd "$SLURM_SUBMIT_DIR"
source scripts/narval/env.sh

cd wsi_pipeline
python extract_features.py \
    --slide_dir "$SLIDES_ROOT" \
    --out_dir "$FEATURES_ROOT" \
    --repo_dir .. \
    --encoders ctranspath uni \
    --num_chunks 40 --chunk_id "$SLURM_ARRAY_TASK_ID" \
    --batch_size 256 --num_workers 10
