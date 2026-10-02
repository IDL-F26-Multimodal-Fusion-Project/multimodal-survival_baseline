#!/bin/bash
# SurvPath omics-only baselines on one Narval A100, one array task per model (MLP, SNN, S-MLP).
# From the repo root:
#     sbatch --account=def-<PI> scripts/narval/run_omics_baseline.sbatch
# Once all three tasks finish, build the comparison table:
#     python run_omics_baseline.py --summarize_only
# Extra arguments are forwarded to run_omics_baseline.py, e.g. --epochs 5 or --studies blca.
#SBATCH --job-name=omics_baseline
#SBATCH --array=0-2
#SBATCH --gpus-per-node=a100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x_%A_%a.out
set -euo pipefail

MODELS=(MLP SNN S-MLP)
MODEL=${MODELS[$SLURM_ARRAY_TASK_ID]}
ENV_DIR="${ENV_DIR:-$HOME/envs/survpath}"

cd "$SLURM_SUBMIT_DIR"
module load StdEnv/2023 python/3.11 scipy-stack
source "$ENV_DIR/bin/activate"

# fail fast if the GPU isn't visible to torch
python -c "import torch; assert torch.cuda.is_available(), 'CUDA not available'; print('GPU:', torch.cuda.get_device_name(0))"

python run_omics_baseline.py --models "$MODEL" "$@"
