#!/bin/bash
# Phase 1 patient join + Hallmark gene input + export folder, start to finish.
# Run from the repo root, on a Narval login node:
#     source scripts/narval/env.sh
#     bash scripts/data_prep/build_all.sh
#
# Steps 01, 02, 04, 05, 06, 07, 08 run in the team venv (pandas, sklearn, torch).
# Step 03 needs openpyxl, which is NOT in the team venv -- it must be run separately,
# inside the throwaway tools venv (see its own header for the exact setup):
#     module load StdEnv/2023 python/3.11
#     virtualenv --no-download $SCRATCH/venvs/tools && source $SCRATCH/venvs/tools/bin/activate
#     pip install openpyxl
#     python scripts/data_prep/03_fetch_tcga_cdr.py
#     deactivate
# This script does NOT run step 03 for you, to avoid silently switching venvs
# mid-script; run it once by hand first (outputs are cached and reused on reruns).
#
# Safe to re-run: every step reads its inputs from disk/the GDC API fresh and
# overwrites its own outputs; nothing here is destructive to files outside
# datasets_csv/, manifests/, or $SCRATCH/idl_exports/.
set -euo pipefail
cd "$(dirname "$0")/../.."  # repo root

for f in manifests/tcga_cdr_luad.csv manifests/tcga_cdr_kirc.csv manifests/tcga_cdr_ucec.csv; do
    if [ ! -f "$f" ]; then
        echo "Missing $f -- run step 03 in the tools venv first (see this script's header)." >&2
        exit 1
    fi
done

echo "=== 01: RNA files -> patients (GDC API) ==="
python3 scripts/data_prep/01_rna_file_map.py luad kirc ucec

echo "=== 02: slides -> patients (filenames on disk) ==="
python3 scripts/data_prep/02_slide_map.py luad kirc ucec

echo "=== 04: frozen patient table + per-cohort metadata/clinical CSVs ==="
python3 scripts/data_prep/04_build_patient_table.py

echo "=== 05: Hallmark + combine gene matrices (reads every in_final_cohort RNA file -- slow, ~5-10 min) ==="
python3 scripts/data_prep/05_build_rna_matrix.py

echo "=== 06: pathway coverage report ==="
python3 scripts/data_prep/06_coverage_report.py

echo "=== 07: export folder for Goodness/Peter (\$SCRATCH/idl_exports/v1) ==="
python3 scripts/data_prep/07_build_export.py

echo "=== 08: smoke test (tcga_luad, hallmarks, no training) ==="
python3 scripts/data_prep/08_smoke_test.py

echo "=== done ==="
