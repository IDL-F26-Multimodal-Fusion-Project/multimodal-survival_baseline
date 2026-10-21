#!/bin/bash
# SLURM job ID: (Samuel/Simbiat fill in after submitting)
set -euo pipefail                          # stop at the first error
cd "$(dirname "$0")/../.."                 # go to the repo root
source config/paths.env                    # PROJ, SLIDES_ROOT, FEATURES_ROOT, HF_HOME, SLURM_ACCOUNT

SLIDES="$SLIDES_ROOT/tcga_luad/slides"
# refuse to submit if there are no slides (the script would otherwise finish with 0 slides and no error)
if ! find "$SLIDES" -name "*.svs" -print -quit 2>/dev/null | grep -q .; then
  echo "No .svs files found under $SLIDES - check SLIDES_ROOT in config/paths.env" >&2
  exit 1
fi

# gpu.sbatch already runs "python", so pass only the script and its options
sbatch --account="$SLURM_ACCOUNT" --array=0-19 --job-name=luad-uni-embed slurm/gpu.sbatch \
  wsi_pipeline/tile_embed/embed_slides.py \
    --slides-dir "$SLIDES" \
    --out-dir "$FEATURES_ROOT/uni/pt_files" \
    --encoder uni \
    --threads 8