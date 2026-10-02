#!/bin/bash
# Download the 2,411 diagnostic slides (~2.6 TB) with the GDC Data Transfer Tool.
# Run on a Narval LOGIN node (compute nodes have no internet), inside tmux so it survives logout:
#     tmux new -s gdc
#     bash wsi_pipeline/download_slides.sh
# If it stops, run it again: files that are already complete are skipped.
set -u
GDC=${GDC:-$HOME/bin/gdc-client}      # path to the gdc-client binary
OUT=${OUT:-$SCRATCH/tcga_wsi}
for s in coadread stad hnsc blca brca; do   # smallest cohorts first
    mkdir -p "$OUT/$s"
    "$GDC" download -m "wsi_pipeline/manifests/gdc_manifest_$s.txt" -d "$OUT/$s" -n 8 --retry-amount 10
done
