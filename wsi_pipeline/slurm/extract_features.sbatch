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
#SBATCH --output=logs/extract_%A_%a.out

module load StdEnv/2023 gcc python/3.11 openslide/4.0.0 opencv/4.12.0
source "$HOME/envs/survpath/bin/activate"     # <-- EDIT: your environment
export HF_HOME="$HOME/hf_cache" HF_HUB_OFFLINE=1  # weights were cached on the login node

cd wsi_pipeline
python extract_features.py \
    --slide_dir "$SCRATCH/tcga_wsi" \
    --out_dir "$SCRATCH/survpath_features" \
    --repo_dir .. \
    --encoders ctranspath uni \
    --num_chunks 40 --chunk_id "$SLURM_ARRAY_TASK_ID" \
    --batch_size 256 --num_workers 10
