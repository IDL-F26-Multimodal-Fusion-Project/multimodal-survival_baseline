#!/bin/bash
# One array task = one (encoder, cohort, model) from `python wsi_pipeline/run_wsi_baselines.py --list`.
# Cohort list comes from config/cohorts.txt, so the task count isn't fixed any more --
# --array is NOT set below and MUST be passed at submission time:
#     python wsi_pipeline/run_wsi_baselines.py --list | tail -1    # see the highest task id
#     sbatch --account="$SLURM_ACCOUNT" --array=0-<highest> wsi_pipeline/slurm/train_wsi.sbatch
# A subset, e.g. one encoder x one cohort: check `--list` for its task ids, then --array=<those ids>
#SBATCH --job-name=survpath_train
#SBATCH --gpus-per-node=a100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=slurm_logs/%x_%A_%a.out
set -euo pipefail

cd "$SLURM_SUBMIT_DIR"
source scripts/narval/env.sh

read -r ID ENC STUDY REST <<< "$(python wsi_pipeline/run_wsi_baselines.py --list | awk -v id="$SLURM_ARRAY_TASK_ID" '$1==id')"
echo "task $ID: $ENC $STUDY $REST"

# copy this cohort's features to the node-local SSD (much faster than reading Lustre every epoch)
SRC="$FEATURES_ROOT/$ENC/pt_files"
mkdir -p "$SLURM_TMPDIR/feats"
python -c "import pandas as pd; print('\n'.join(s[:-4]+'.pt' for s in pd.read_csv('datasets_csv/metadata/tcga_$STUDY.csv').slide_id.unique()))" > "$SLURM_TMPDIR/files.txt"
rsync -a --files-from="$SLURM_TMPDIR/files.txt" "$SRC/" "$SLURM_TMPDIR/feats/" 2>&1 | tail -3
echo "copied $(ls "$SLURM_TMPDIR/feats" | wc -l) / $(wc -l < "$SLURM_TMPDIR/files.txt") feature files"

python wsi_pipeline/run_wsi_baselines.py --task_id "$SLURM_ARRAY_TASK_ID" --feat_dir "$SLURM_TMPDIR/feats"
