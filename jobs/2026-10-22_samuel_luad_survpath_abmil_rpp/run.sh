#!/bin/bash
# SurvPath and ABMIL, 5 site-held-out folds, one independent 1-GPU job per (model, fold).
# Written for Simbiat (joyinola) to run on Narval under rpp-uanazodo; step-by-step guide:
#     docs/runbook_survpath_abmil_simbiat.md
#
# Usage (repo root of your own clone):
#     bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh check    # pre-flight only, submits nothing
#     bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh smoke    # 1 epoch of fold 0 per model, via srun (~5 min)
#     bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh dry      # print the 10 sbatch commands, submit nothing
#     bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh submit   # submit the 10 jobs
#     bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh rescore  # re-score the saved checkpoints, no training
#
# Optional environment overrides (defaults in brackets):
#     MODELS       "survpath abmil"   which models to run
#     COHORT       luad               luad | kirc | ucec
#     ACCOUNT      rpp-uanazodo       SLURM account
#     FEATURES_DIR /scratch/sadeniji/idl_shared/features/uni/pt_files   (Samuel's UNI features, shared by ACL)
#     OUT_ROOT     $RESULTS_ROOT from config/paths.env   (must be writable by you)
#
# Not an array job: gpu.sbatch would pass $SLURM_ARRAY_TASK_ID through to main.py unexpanded.
#
# --results_dir is passed as an absolute path: main.py does os.path.join("./results", <dir>),
# which drops "./results" for an absolute <dir>. That keeps output out of the repo's
# `results` symlink (it points at Samuel's scratch, which is read-only for anyone else).
# Each fold writes <OUT_ROOT>/<model>_<cohort>/fold_<i>/<param_code>/summary_partial_<i>_<i+1>.csv
#
# Submitted job IDs:
#   survpath f0: 6856731
#   survpath f1: 6856732
#   survpath f2: 6856733
#   survpath f3: 6856734
#   survpath f4: 6856735
#   abmil f0: 6856736
#   abmil f1: 6856737
#   abmil f2: 6856739
#   abmil f3: 6856740
#   abmil f4: 6856741
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
# env.sh reads $PROJ/config/paths.env; an inherited PROJ can point at another clone, so
# pin it to this checkout.
PROJ="$(pwd)"
source scripts/narval/env.sh

MODE="${1:-}"
MODELS="${MODELS:-survpath abmil}"
COHORT="${COHORT:-luad}"
ACCOUNT="${ACCOUNT:-rpp-uanazodo}"
FEATURES_DIR="${FEATURES_DIR:-/scratch/sadeniji/idl_shared/features/uni/pt_files}"
OUT_ROOT="${OUT_ROOT:-${RESULTS_ROOT:?RESULTS_ROOT is not set; add it to config/paths.env}}"
EPOCHS=20
TIME=02:00:00   # measured ~15-20 min per SurvPath fold; staying under 3 h keeps the short-job queues
MEM=64G         # gpu.sbatch's 120G is more than needed and slows scheduling

case "$COHORT" in
  luad) LABEL_FILE=datasets_csv/metadata/tcga_luad_available.csv ;;  # 9 slides without features removed
  kirc|ucec) LABEL_FILE=datasets_csv/metadata/tcga_$COHORT.csv ;;
  *) echo "COHORT must be luad, kirc or ucec" >&2; exit 1 ;;
esac

# Model-specific arguments. Both use SurvPath's paper settings (RAdam, lr 5e-4, wd 1e-3).
model_args() {
  case "$1" in
    survpath) echo "--modality survpath --fix_omics_alignment" ;;
    abmil)    echo "--modality abmil_wsi" ;;
    *) echo "unknown model '$1' (use survpath or abmil)" >&2; exit 1 ;;
  esac
}

# Arguments shared by every run; $1 = fold, $2 = results dir, $3 = epochs.
common_args() {
  echo --study "tcga_$COHORT" --task survival --type_of_path hallmarks \
    --data_root_dir "$FEATURES_DIR" --label_file "$LABEL_FILE" \
    --omics_dir "datasets_csv/raw_rna_data/hallmarks/$COHORT" \
    --label_col survival_months --encoding_dim 1024 --bag_loss nll_surv \
    --which_splits 5foldcv --split_dir splits --k 5 --k_start "$1" --k_end "$(($1 + 1))" \
    --results_dir "$2" \
    --batch_size 1 --lr 0.0005 --opt radam --reg 0.001 --alpha_surv 0.5 --weighted_sample \
    --max_epochs "$3" --n_classes 4 --num_patches 4096 --wsi_projection_dim 256 \
    --encoding_layer_1_dim 8 --encoding_layer_2_dim 16 --encoder_dropout 0.25 --seed 1
}

preflight() {
  local ok=1
  echo "account=$ACCOUNT  cohort=$COHORT  models=[$MODELS]"
  echo "features=$FEATURES_DIR"
  echo "label_file=$LABEL_FILE"
  echo "out_root=$OUT_ROOT"
  if ! id -nG | tr ' ' '\n' | grep -qx "$ACCOUNT"; then
    echo "FAIL: you are not in the $ACCOUNT group (id -nG)"; ok=0
  fi
  if [ ! -r "$FEATURES_DIR" ]; then
    echo "FAIL: cannot read $FEATURES_DIR (ask Samuel to check the ACLs in docs/narval_access.md)"; ok=0
  else
    python - "$LABEL_FILE" "$FEATURES_DIR" <<'PY' || ok=0
import os, sys, pandas as pd
lab = pd.read_csv(sys.argv[1])
stems = lab.slide_id.str.replace(r"\.svs$", "", regex=True)
missing = [s for s in stems if not os.access(os.path.join(sys.argv[2], s + ".pt"), os.R_OK)]
print(f"features: {len(stems) - len(missing)}/{len(stems)} slides readable, {lab.case_id.nunique()} patients")
if missing:
    print("FAIL: missing or unreadable .pt files, e.g.", missing[:3]); sys.exit(1)
PY
  fi
  mkdir -p "$OUT_ROOT" 2>/dev/null || true
  if ! touch "$OUT_ROOT/.write_test" 2>/dev/null; then
    echo "FAIL: cannot write to $OUT_ROOT (set RESULTS_ROOT in config/paths.env to your own scratch)"; ok=0
  else
    rm -f "$OUT_ROOT/.write_test"
  fi
  if ! touch slurm_logs/.write_test 2>/dev/null; then
    echo "FAIL: cannot write to slurm_logs/ in this clone"; ok=0
  else
    rm -f slurm_logs/.write_test
  fi
  python -c "import torch, sksurv; print('venv ok: torch', torch.__version__)" || ok=0
  if [ "$ok" = 1 ]; then echo "PRE-FLIGHT OK"; else echo "PRE-FLIGHT FAILED" >&2; exit 1; fi
}

case "$MODE" in
  check)
    preflight
    ;;
  smoke)
    preflight
    for m in $MODELS; do
      echo "=== smoke test: $m, fold 0, 1 epoch ==="
      # shellcheck disable=SC2046
      srun --account="$ACCOUNT" --gpus-per-node=a100:1 --cpus-per-task=12 --mem=60G --time=00:20:00 \
        --job-name="$m-$COHORT-smoke" python main.py \
        $(common_args 0 "$OUT_ROOT/${m}_${COHORT}/smoke" 1) $(model_args "$m")
      find "$OUT_ROOT/${m}_${COHORT}/smoke" -name "summary_partial_0_1.csv" -exec sh -c 'echo "--> $1"; cat "$1"' _ {} \;
    done
    ;;
  dry|submit)
    preflight
    for m in $MODELS; do
      for i in 0 1 2 3 4; do
        cmd=(sbatch --account="$ACCOUNT" --time="$TIME" --mem="$MEM" --job-name="$m-$COHORT-f$i"
             slurm/gpu.sbatch main.py)
        # shellcheck disable=SC2207
        cmd+=($(common_args "$i" "$OUT_ROOT/${m}_${COHORT}/fold_$i" "$EPOCHS") $(model_args "$m"))
        if [ "$MODE" = dry ]; then echo "${cmd[*]}"; else "${cmd[@]}"; fi
      done
    done
    ;;
  rescore)
    # Re-run only the evaluation on each fold's saved checkpoint (after a metric fix).
    # Results go to <OUT_ROOT>/<model>_<cohort>_rescored/fold_<i>/.
    preflight
    for m in $MODELS; do
      for i in 0 1 2 3 4; do
        ckpt=$(dirname "$(find "$OUT_ROOT/${m}_${COHORT}/fold_$i" -name "s_${i}_checkpoint.pt" | head -1)")
        [ -f "$ckpt/s_${i}_checkpoint.pt" ] || { echo "no checkpoint for $m fold $i" >&2; exit 1; }
        # shellcheck disable=SC2046
        sbatch --account="$ACCOUNT" --time=00:30:00 --mem="$MEM" --job-name="$m-$COHORT-rescore-f$i" \
          slurm/gpu.sbatch scripts/rescore_checkpoints.py \
          $(common_args "$i" "$OUT_ROOT/${m}_${COHORT}_rescored/fold_$i" "$EPOCHS") $(model_args "$m") \
          --checkpoint_dir "$ckpt"
      done
    done
    ;;
  *)
    sed -n '2,17p' "$0"; exit 1
    ;;
esac
