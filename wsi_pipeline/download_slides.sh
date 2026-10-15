#!/bin/bash
# Download the 2,411 diagnostic slides (~2.6 TB) with the GDC Data Transfer Tool.
# Run on a Narval LOGIN node (compute nodes have no internet), inside tmux so it survives logout:
#     tmux new -s gdc
#     bash wsi_pipeline/download_slides.sh
# If it stops, run it again: files that are already complete are skipped.
#
# Cohort list comes from config/cohorts.txt (repo root), filtered to cohorts that have a
# wsi_pipeline/manifests/gdc_manifest_<cohort>.txt. luad/kirc/ucec are skipped here on purpose:
# their slides are already downloaded (via download_all.sh, into $SCRATCH/tcga_<cohort>/slides/,
# a different manifest naming convention) -- extract_features.py's --slide_dir search is
# recursive, so it finds them there without needing a second copy under $OUT.
set -u
GDC=${GDC:-$HOME/bin/gdc-client}      # path to the gdc-client binary
OUT=${OUT:-$SCRATCH/tcga_wsi}
REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
while IFS= read -r s; do
    [ -z "$s" ] && continue
    case "$s" in \#*) continue ;; esac
    manifest="wsi_pipeline/manifests/gdc_manifest_$s.txt"
    if [ ! -f "$manifest" ]; then
        echo "skipping $s: no $manifest (already downloaded elsewhere, or not built yet -- see wsi_pipeline/make_manifests.py)"
        continue
    fi
    mkdir -p "$OUT/$s"
    "$GDC" download -m "$manifest" -d "$OUT/$s" -n 8 --retry-amount 10
done < "$REPO_ROOT/config/cohorts.txt"
