#!/bin/bash
# Overnight queue, one cohort at a time. Safe to rerun: finished files are skipped.
REPO=$(pwd)
QUEUE="${QUEUE:-LUAD KIRC UCEC HNSC BRCA STAD BLCA}"
module load python scipy-stack 2>/dev/null
for c in $QUEUE; do
  lc=$(echo "$c" | tr 'A-Z' 'a-z')
  echo "===== $c  start $(date) ====="
  python make_project_manifests.py "$c" || continue
  kinds="slides rna"
  if [ -f "datasets_csv/metadata/tcga_${lc}.csv" ]; then
    python make_manifest.py "$lc" && mv "gdc_manifest_${lc}.txt" "manifests/gdc_manifest_${lc}_slides.txt"
    kinds="slides"
  fi
  for kind in $kinds; do
    mkdir -p "$SCRATCH/tcga_${lc}/$kind" && cd "$SCRATCH/tcga_${lc}/$kind"
    gdc-client download -m "$REPO/manifests/gdc_manifest_${lc}_${kind}.txt" -n 8 --retry-amount 5 \
      >> "$SCRATCH/gdc_${lc}_${kind}.log" 2>&1
    echo "$c $kind finished $(date): $(find . -type f \( -name '*.svs' -o -name '*.tsv' \) | wc -l) files, $(du -sh . | cut -f1)"
    cd "$REPO"
  done
done
echo "ALL DONE $(date)"
