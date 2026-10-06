#!/bin/bash
# One array task = one (encoder, cohort, model) from `python wsi_pipeline/run_wsi_baselines.py --list` (130 total).
# Submit from the repo root:   sbatch wsi_pipeline/slurm/train_wsi.sbatch
# A subset, e.g. CTransPath BLCA only:  sbatch --array=13-25 wsi_pipeline/slurm/train_wsi.sbatch
#SBATCH --job-name=survpath_train
#SBATCH --account=def-uanazodo-ab
#SBATCH --gpus-per-node=a100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --array=0-129%20
#SBATCH --output=logs/train_%A_%a.out

module load StdEnv/2023 gcc python/3.11 openslide/4.0.0 opencv/4.12.0
source "$HOME/envs/survpath/bin/activate"     # <-- EDIT: your environment

read -r ID ENC STUDY REST <<< "$(python wsi_pipeline/run_wsi_baselines.py --list | awk -v id="$SLURM_ARRAY_TASK_ID" '$1==id')"
echo "task $ID: $ENC $STUDY $REST"

# copy this cohort's features to the node-local SSD (much faster than reading Lustre every epoch)
SRC="$SCRATCH/survpath_features/$ENC/pt_files"
mkdir -p "$SLURM_TMPDIR/feats"
python -c "import pandas as pd; print('\n'.join(s[:-4]+'.pt' for s in pd.read_csv('datasets_csv/metadata/tcga_$STUDY.csv').slide_id.unique()))" > "$SLURM_TMPDIR/files.txt"
rsync -a --files-from="$SLURM_TMPDIR/files.txt" "$SRC/" "$SLURM_TMPDIR/feats/" 2>&1 | tail -3
echo "copied $(ls "$SLURM_TMPDIR/feats" | wc -l) / $(wc -l < "$SLURM_TMPDIR/files.txt") feature files"

python wsi_pipeline/run_wsi_baselines.py --task_id "$SLURM_ARRAY_TASK_ID" --feat_dir "$SLURM_TMPDIR/feats"
