#!/bin/bash
# Usage: bash jobs/2026-10-22_samuel_survpath_luad/run.sh
# Submits SurvPath on TCGA-LUAD, one independent 1-GPU job per site-held-out fold (0-4),
# so all folds run in parallel. Not an array job: gpu.sbatch would pass
# $SLURM_ARRAY_TASK_ID through to main.py unexpanded.
#
# main.py prepends ./results to --results_dir and appends a param-code subfolder, and with
# a single fold it writes summary_partial_<i>_<i+1>.csv (not summary.csv), i.e.
#   results/survpath_luad/fold_<i>/<param_code>/summary_partial_<i>_<i+1>.csv
# Collect with: python scripts/collect_fold_results.py
#
# Submitted job IDs:
#   fold 0: 6794277
#   fold 1: 6794278
#   fold 2: 6794279
#   fold 3: 6794280
#   fold 4: 6794281
#   2026-10-22: all 5 cancelled while PENDING (Priority; estimated start 2026-10-23 14:19), never ran.
#   (fold-0 1-epoch smoke test, srun: 6794156 -- ran under rpp-uanazodo by mistake, see config.yaml)
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
# env.sh reads $PROJ/config/paths.env; an inherited PROJ can point at another clone
# whose paths.env names a different account, so pin it to this checkout.
PROJ="$(pwd)"
source scripts/narval/env.sh
if [ "$SLURM_ACCOUNT" = "rpp-uanazodo" ]; then
  echo "SLURM_ACCOUNT is rpp-uanazodo, which is rejecting jobs; use def-uanazodo-ab." >&2
  exit 1
fi

LABEL_FILE=datasets_csv/metadata/tcga_luad_available.csv

for i in 0 1 2 3 4; do
  # gpu.sbatch already runs "python", so pass only the script and its options
  sbatch --account="$SLURM_ACCOUNT" --time=04:00:00 --job-name="survpath-luad-f$i" \
    slurm/gpu.sbatch main.py \
    --study tcga_luad --task survival --modality survpath --type_of_path hallmarks \
    --data_root_dir "$FEATURES_ROOT/uni/pt_files" --label_file "$LABEL_FILE" \
    --omics_dir datasets_csv/raw_rna_data/hallmarks/luad \
    --label_col survival_months --encoding_dim 1024 --bag_loss nll_surv \
    --which_splits 5foldcv --split_dir splits --k 5 --k_start "$i" --k_end "$((i + 1))" \
    --results_dir "survpath_luad/fold_$i" \
    --batch_size 1 --lr 0.0005 --opt radam --reg 0.001 --alpha_surv 0.5 --weighted_sample \
    --max_epochs 20 --n_classes 4 --num_patches 4096 --wsi_projection_dim 256 \
    --encoding_layer_1_dim 8 --encoding_layer_2_dim 16 --encoder_dropout 0.25 --seed 1 \
    --fix_omics_alignment
done
