#!/bin/bash
# Usage: bash jobs/2026-10-23_samuel_survpath_repro/run.sh <cohort>
#   cohort: blca | brca | coadread | hnsc | stad   (SurvPath paper cohorts)
# Submits 5 single-GPU jobs, one per fold (not an array: gpu.sbatch passes its arguments
# through unexpanded, so $SLURM_ARRAY_TASK_ID cannot reach --k_start). Each writes
# results/repro_survpath/<cohort>/fold_<i>/<exp code>/summary_partial_<i>_<i+1>.csv.
# Uses datasets_csv/metadata/tcga_<cohort>_available.csv instead of tcga_<cohort>.csv when
# it exists (rows whose slide has no CTransPath .pt file removed).
#
# Submitted job IDs:
#   blca  folds 0-4: 6894156 6894157 6894159 6894162 6894163 (rpp-uanazodo, 14:06 Eastern)
#   brca  folds 0-4: 6894706 6894707 6894708 6894710 6894711 (rpp-uanazodo, 14:12 Eastern)
#   hnsc  folds 0-4: 6895468 6895469 6895470 6895471 6895472 (rpp-uanazodo, 14:20 Eastern)
#   coadread folds 0-4: 6901783 6901784 6901785 6901786 6901787 (rpp-uanazodo, 15:37 Eastern)
#   stad  folds 0-4: 6901793 6901794 6901795 6901796 6901797 (rpp-uanazodo, 15:37 Eastern)
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
source scripts/narval/env.sh
PROJ="$(pwd)"   # paths.env may point PROJ at another clone; this worktree's code is what runs
# GPU jobs go to the RAC allocation (higher priority); paths.env's SLURM_ACCOUNT (def-uanazodo-ab)
# has no rpp CPU counterpart, so CPU jobs (verify_features) still use $SLURM_ACCOUNT.
GPU_ACCOUNT="${GPU_ACCOUNT:-rpp-uanazodo}"

COHORT="${1:?usage: run.sh <cohort>}"

LABEL_FILE="datasets_csv/metadata/tcga_${COHORT}.csv"
if [ -f "datasets_csv/metadata/tcga_${COHORT}_available.csv" ]; then
  LABEL_FILE="datasets_csv/metadata/tcga_${COHORT}_available.csv"
fi
echo "label file: $LABEL_FILE"

for i in 0 1 2 3 4; do
  # gpu.sbatch already runs "python", so pass only the script and its options
  sbatch --account="$GPU_ACCOUNT" --time=03:00:00 --job-name="repro-${COHORT}-f${i}" \
    slurm/gpu.sbatch main.py \
    --study "tcga_${COHORT}" --task survival \
    --label_file "$LABEL_FILE" \
    --omics_dir "datasets_csv/raw_rna_data/combine/${COHORT}" \
    --data_root_dir "$FEATURES_ROOT/ctranspath/pt_files" \
    --split_dir splits --which_splits 5foldcv --k 5 --k_start "$i" --k_end "$((i + 1))" \
    --results_dir "repro_survpath/${COHORT}/fold_${i}" \
    --modality survpath --type_of_path combine --label_col survival_months_dss \
    --encoding_dim 768 --bag_loss nll_surv --n_classes 4 --num_patches 4096 \
    --wsi_projection_dim 256 --batch_size 1 --opt radam --lr 0.0005 --reg 0.0001 \
    --alpha_surv 0.5 --weighted_sample --max_epochs 20 \
    --encoding_layer_1_dim 8 --encoding_layer_2_dim 16 --encoder_dropout 0.25 --seed 1 \
    --fix_omics_alignment
done
