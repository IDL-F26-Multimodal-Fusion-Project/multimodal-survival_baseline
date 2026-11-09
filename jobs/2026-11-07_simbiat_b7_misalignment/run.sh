#!/bin/bash
# B7: SurvPath through main.py with the released RNA misalignment (survpath fetches RNA by
# row position, i.e. other patients' RNA; datasets/dataset_survival.py:661), against the
# same command with --fix_omics_alignment. Tests how much SurvPath depends on correct RNA,
# which is the likely reason the paper's SurvPath beat its RNA-only baselines.
#
# Pairs, LUAD, 5 hospital-held-out folds, 20 epochs, last epoch scored (as all baselines):
#   misaligned  seeds 1 2 3   -> $RESULTS_ROOT/b7/misaligned_luad/seed<s>/
#   aligned     seeds 2 3     -> $RESULTS_ROOT/b7/aligned_luad/seed<s>/
#   aligned seed 1 is the existing run in jobs/2026-10-22_samuel_luad_survpath_abmil_rpp (0.572)
# Same arguments as that run, except the alignment flag and the seed.
#
#   bash jobs/2026-11-07_simbiat_b7_misalignment/run.sh dry
#   bash jobs/2026-11-07_simbiat_b7_misalignment/run.sh submit
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
PROJ="$(pwd)"
source scripts/narval/env.sh

MODE="${1:-dry}"
ACCOUNT="${ACCOUNT:-rpp-uanazodo}"
FEATURES_DIR="${FEATURES_DIR:-/scratch/sadeniji/idl_shared/features/uni/pt_files}"
OUT="${RESULTS_ROOT:?}/b7"
COHORT=luad

args() {  # $1 = results dir, $2 = seed
  echo --study "tcga_$COHORT" --task survival --type_of_path hallmarks \
    --data_root_dir "$FEATURES_DIR" --label_file datasets_csv/metadata/tcga_luad_available.csv \
    --omics_dir "datasets_csv/raw_rna_data/hallmarks/$COHORT" \
    --label_col survival_months --encoding_dim 1024 --bag_loss nll_surv \
    --which_splits 5foldcv --split_dir splits --k 5 --k_start 0 --k_end 5 \
    --results_dir "$1" \
    --batch_size 1 --lr 0.0005 --opt radam --reg 0.001 --alpha_surv 0.5 --weighted_sample \
    --max_epochs 20 --n_classes 4 --num_patches 4096 --wsi_projection_dim 256 \
    --encoding_layer_1_dim 8 --encoding_layer_2_dim 16 --encoder_dropout 0.25 --seed "$2" \
    --modality survpath
}

mkdir -p slurm_logs
submit() {  # $1 = variant, $2 = seed, $3 = extra flag
  # shellcheck disable=SC2207
  local cmd=(sbatch --account="$ACCOUNT" --time=03:00:00 --mem=64G --job-name="b7-$1-s$2"
             slurm/gpu.sbatch main.py $(args "$OUT/$1_$COHORT/seed$2" "$2") $3)
  if [ "$MODE" = submit ]; then "${cmd[@]}"; else echo "${cmd[*]}"; fi
}

for s in 1 2 3; do submit misaligned "$s" ""; done
for s in 2 3; do submit aligned "$s" "--fix_omics_alignment"; done
