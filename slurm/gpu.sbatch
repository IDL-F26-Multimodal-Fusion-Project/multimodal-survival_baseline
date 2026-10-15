#!/bin/bash
# Generic 1-GPU job template. Submit from the repo root, with your account from
# config/paths.env and the python command to run after the script name:
#     source scripts/narval/env.sh
#     sbatch --account="$SLURM_ACCOUNT" slurm/gpu.sbatch main.py --study tcga_luad ...
#
# Account is passed at submit time (not hardcoded here) so this file works for anyone
# regardless of which SLURM allocation they use.
#SBATCH --job-name=survival-gpu
#SBATCH --gpus-per-node=a100:1
#SBATCH --cpus-per-task=12
#SBATCH --mem=120G
#SBATCH --time=08:00:00
#SBATCH --output=slurm_logs/%x_%A_%a.out
set -euo pipefail

cd "$SLURM_SUBMIT_DIR"
source scripts/narval/env.sh
python "$@"
