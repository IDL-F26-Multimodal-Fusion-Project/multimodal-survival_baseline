#!/bin/bash
# SLURM job ID: (Samuel/Simbiat fill in after submitting)
set -euo pipefail                          # stop at the first error
cd "$(dirname "$0")/../.."                 # go to the repo root
source config/paths.env                    # PROJ, SLIDES_ROOT, FEATURES_ROOT, HF_HOME, SLURM_ACCOUNT

sbatch --account="$SLURM_ACCOUNT" --array=0-19 slurm/gpu.sbatch \
  python wsi_pipeline/tile_embed/embed_slides.py \
    --slides-dir "$SLIDES_ROOT/tcga_luad/slides" \
    --out-dir "$FEATURES_ROOT/uni/pt_files" \
    --encoder uni \
    --threads 8