#!/bin/bash
# Submitted by: <fill in your name here when you run this>
# SLURM job ID: <fill in after `sbatch` prints it, then commit this file>
#
# Run from the repo root:
#     bash jobs/2026-10-15_peter_cox_baseline_blca/run.sh
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
source scripts/narval/env.sh
sbatch --account="$SLURM_ACCOUNT" slurm/cpu.sbatch \
    jobs/2026-10-15_peter_cox_baseline_blca/cox_baseline.py --study blca
