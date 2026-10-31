#!/bin/bash
# Submit one survext config: one GPU job per (fold, seed).
#
#   source scripts/narval/env.sh
#   bash jobs/survext/submit.sh configs/ablations/R0.yaml luad "1" "0 1 2 3 4"
#   bash jobs/survext/submit.sh configs/ablations/R0.yaml luad "1 2 3"          # all 5 folds
#   DRY=1 bash jobs/survext/submit.sh ...      # print the sbatch commands only
#
# Args: CONFIG COHORT [SEEDS] [FOLDS] [extra --set overrides...]
# Results: $RESULTS_ROOT/survext/<config_id>/<cohort>/seed<s>/fold<k>/
# Then:    python -m survext.eval.collect --results_root $RESULTS_ROOT
set -euo pipefail

CONFIG="$1"; COHORT="$2"; SEEDS="${3:-1 2 3}"; FOLDS="${4:-0 1 2 3 4}"
shift $(( $# < 4 ? $# : 4 ))
EXTRA=("$@")
ACCOUNT="${ACCOUNT:-rpp-uanazodo}"       # GPU allocation. rpp only rejected CPU-only jobs:
                                          # use def-uanazodo-ab for CPU work, never for these GPU jobs
TIME="${TIME:-03:00:00}"
MEM="${MEM:-64G}"
ID="$(python -c "import yaml,sys; print(yaml.safe_load(open('$CONFIG'))['config_id'])")"

mkdir -p slurm_logs
for s in $SEEDS; do
  for k in $FOLDS; do
    cmd=(sbatch --account="$ACCOUNT" --time="$TIME" --mem="$MEM" --job-name="sx-$ID-$COHORT-s$s-f$k"
         slurm/gpu.sbatch -m survext.train.train_survival --config "$CONFIG" --cohort "$COHORT"
         --fold "$k" --seed "$s")
    if [ ${#EXTRA[@]} -gt 0 ]; then cmd+=(--set "${EXTRA[@]}"); fi
    if [ "${DRY:-0}" = "1" ]; then echo "${cmd[*]}"; else "${cmd[@]}"; fi
  done
done
