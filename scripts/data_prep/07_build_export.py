"""Phase 1 patient join, step C: export folder for Goodness and Peter (off-cluster).

Writes $SCRATCH/idl_exports/v1/ (NOT in git):
  - patient_table_v1.csv            (copy of manifests/patient_table_v1.csv)
  - hallmarks_rna_clean_<cohort>.csv (copy of datasets_csv/raw_rna_data/hallmarks/<cohort>/rna_clean.csv)
  - rna_full_<cohort>.csv.gz         protein-coding genes only, log2(TPM+1), in_final_cohort
                                     patients -- for Peter's elastic-net Cox baseline
  - README.md, MD5SUMS

Reuses the per-cohort cache written by 05_build_rna_matrix.py
($SCRATCH/data_prep_cache/<cohort>_tpm_dedup.csv.gz and _kept_gene_ids.csv) instead of
re-reading each cohort's ~500 RNA files.

Usage (from repo root, after 04 and 05):
    source scripts/narval/env.sh
    python scripts/data_prep/07_build_export.py
"""
import glob
import hashlib
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import MANIFEST_DIR, REPO_ROOT, read_star_counts  # noqa: E402

CACHE_DIR = os.path.join(os.environ.get("SCRATCH", "/tmp"), "data_prep_cache")
EXPORT_DIR = os.path.join(os.environ.get("SCRATCH", "/tmp"), "idl_exports", "v1")
COHORTS = ["luad", "kirc", "ucec"]


def gene_type_by_id():
    """gene_type is an Ensembl-id attribute, identical across every TCGA STAR-Counts
    file on the same GENCODE build (confirmed: all 3 cohorts' files are GENCODE v36,
    see docs/patient_join.md) -- one file is enough to build the lookup table."""
    any_file = next(glob.iglob(os.path.join(os.environ["RNA_ROOT"], "tcga_luad", "rna", "*", "*.tsv")))
    df = read_star_counts(any_file, usecols=["gene_id", "gene_type"])
    return df["gene_type"]


def main():
    os.makedirs(EXPORT_DIR, exist_ok=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT,
                             capture_output=True, text=True).stdout.strip()

    shutil.copy(os.path.join(MANIFEST_DIR, "patient_table_v1.csv"), EXPORT_DIR)

    gtype = gene_type_by_id()
    counts = {}
    for cohort in COHORTS:
        shutil.copy(
            os.path.join(REPO_ROOT, "datasets_csv", "raw_rna_data", "hallmarks", cohort, "rna_clean.csv"),
            os.path.join(EXPORT_DIR, f"hallmarks_rna_clean_{cohort}.csv"))

        raw = pd.read_csv(os.path.join(CACHE_DIR, f"{cohort}_tpm_dedup.csv.gz"), index_col=0)
        kept_ids = pd.read_csv(os.path.join(CACHE_DIR, f"{cohort}_kept_gene_ids.csv"), index_col=0)["gene_id"]
        protein_coding_symbols = [s for s in raw.columns if gtype.get(kept_ids.get(s), None) == "protein_coding"]

        full = np.log2(raw[protein_coding_symbols].astype("float64") + 1.0).round(4)
        out_path = os.path.join(EXPORT_DIR, f"rna_full_{cohort}.csv.gz")
        full.to_csv(out_path, compression="gzip")
        counts[cohort] = {"n_patients": full.shape[0], "n_genes": full.shape[1]}
        print(f"{cohort}: rna_full -> {full.shape[0]} patients x {full.shape[1]} protein-coding genes -> {out_path}")

    readme = f"""# IDL Phase 1 export, v1

Built {pd.Timestamp.now().strftime('%Y-%m-%d')} from commit `{commit}` of
multimodal-survival_baseline. For Goodness and Peter (off-cluster) -- not in git.

## Files

| File | Rows | Columns | What it is |
|---|---|---|---|
| `patient_table_v1.csv` | 1 per patient (union of luad/kirc/ucec) | see header | Full join record: which patients have a slide, primary-tumor RNA, and valid survival, and why not when they don't (`exclusion_reason`). `in_final_cohort` marks who's usable. |
| `hallmarks_rna_clean_<cohort>.csv` | 1 per in_final_cohort patient (index = case_id) | 4241 genes (50 Hallmark pathways) | log2(TPM + 0.001), same gene columns/order as the repo's existing cohorts. Not standardized -- the training loader fits its own scaler per fold. |
| `rna_full_<cohort>.csv.gz` | 1 per in_final_cohort patient (index = case_id) | protein-coding genes only (gene_type == protein_coding) | log2(TPM + 1) -- a different transform from the hallmarks files, meant for Peter's elastic-net Cox baseline, not the SurvPath pathway-token model. |

## Conventions

- `censorship = 1 - event`: `censorship == 0` means the death was observed.
- `case_id` = first 12 characters of the TCGA barcode (one row per patient).
- `site` = barcode characters 6-7 (tissue source site).
- Survival time is in months (`os_months`, `dss_months`, `pfi_months` in `patient_table_v1.csv`;
  `survival_months`/`_dss`/`_pfi` in the per-cohort metadata CSVs this export doesn't
  include -- ask Samuel/Simbiat for `datasets_csv/metadata/tcga_<cohort>.csv` if you need
  the per-slide version).
- Source: TCGA-CDR (Liu et al., Cell 2018) for survival/clinical; GDC for RNA-seq
  (STAR-Counts, GENCODE v36) and slide identity. See `docs/patient_join.md` in the repo
  for the full methodology, QC, and open questions.

See `MD5SUMS` to verify a copy of this folder wasn't corrupted in transit.
"""
    with open(os.path.join(EXPORT_DIR, "README.md"), "w") as fh:
        fh.write(readme)

    md5_lines = []
    for fname in sorted(os.listdir(EXPORT_DIR)):
        fpath = os.path.join(EXPORT_DIR, fname)
        if os.path.isfile(fpath) and fname != "MD5SUMS":
            with open(fpath, "rb") as fh:
                md5_lines.append(f"{hashlib.md5(fh.read()).hexdigest()}  {fname}")
    with open(os.path.join(EXPORT_DIR, "MD5SUMS"), "w") as fh:
        fh.write("\n".join(md5_lines) + "\n")

    total_size = sum(os.path.getsize(os.path.join(EXPORT_DIR, f)) for f in os.listdir(EXPORT_DIR))
    print(f"\n{EXPORT_DIR}: {len(os.listdir(EXPORT_DIR))} files, {total_size/1e6:.1f} MB")


if __name__ == "__main__":
    main()
