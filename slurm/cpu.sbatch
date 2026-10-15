#!/bin/bash
# Generic CPU-only job template (manifests, metadata building, Cox baselines, small
# eval jobs). Submit from the repo root, with your account from config/paths.env and
# the python command to run after the script name:
#     source scripts/narval/env.sh
#     sbatch --account="$SLURM_ACCOUNT" slurm/cpu.sbatch run_omics_baseline.py --studies blca
#
# Account is passed at submit time (not hardcoded here) so this file works for anyone
# regardless of which SLURM allocation they use.
#SBATCH --job-name=survival-cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=slurm_logs/%x_%A_%a.out
set -euo pipefail

cd "$SLURM_SUBMIT_DIR"
source scripts/narval/env.sh
python "$@"
