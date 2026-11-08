#!/bin/bash
# Submit B3, B4 and B6 (R0) on LUAD, KIRC, UCEC: 3 seeds x 5 folds = 135 trainings in 6
# one-GPU jobs. Safe to re-run: finished trainings are skipped (see survext/train/run_batch.py).
#
#   source scripts/narval/env.sh
#   DRY=1 bash jobs/survext/submit_baselines.sh    # print the sbatch commands only
#   bash jobs/survext/submit_baselines.sh
#
# Metrics and weights: $RESULTS_ROOT/survext/<config_id>/<cohort>/seed<s>/fold<k>/
set -euo pipefail

ACCOUNT="${ACCOUNT:-rpp-uanazodo}"
TIME="${TIME:-04:00:00}"
MEM="${MEM:-64G}"
SEEDS="${SEEDS:-1 2 3}"
FOLDS="${FOLDS:-0 1 2 3 4}"
A=configs/ablations

mkdir -p slurm_logs
submit() {  # job name, cohort, config files...
  local name="$1" cohort="$2"; shift 2
  # shellcheck disable=SC2086
  local cmd=(sbatch --account="$ACCOUNT" --time="$TIME" --mem="$MEM" --job-name="$name"
             slurm/gpu.sbatch -m survext.train.run_batch --configs "$@" --cohort "$cohort"
             --seeds $SEEDS --folds $FOLDS --set save_checkpoint=true)
  if [ "${DRY:-0}" = "1" ]; then echo "${cmd[*]}"; else "${cmd[@]}"; fi
}

for c in luad kirc ucec; do
  submit "sx-B6-$c" "$c" "$A/R0.yaml"
  submit "sx-B4B3-$c" "$c" "$A/B4.yaml" "$A/B3.yaml"
done
