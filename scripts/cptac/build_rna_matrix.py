"""CPTAC RNA in exactly the TCGA input format (external test).

For each cohort (luad, ccrcc, ucec):
  1. Map every downloaded STAR count file to its case and sample through the GDC API.
  2. Keep one primary-tumour file per patient (several: the one whose sample submitter_id
     sorts first; every choice is logged).
  3. Same transform as TCGA (scripts/data_prep/05_build_rna_matrix.py): tpm_unstranded,
     duplicate gene symbols collapsed to the Ensembl ID with the highest mean TPM,
     log2(TPM + 0.001), columns reindexed to TCGA's Hallmark gene order.
  4. Also log2(TPM + 1) on TCGA's full protein-coding column set (for B2, as in
     scripts/data_prep/07_build_export.py).
Both CPTAC and TCGA files are GENCODE v36 (checked in Artefacts Outputs/cptac_download_2026-10-31.md).

Outputs (not committed; patient-level data):
  $SCRATCH/cptac/<cohort>/rna_hallmarks.csv     patients x 4,241 Hallmark genes
  $SCRATCH/cptac/<cohort>/rna_full.csv.gz       patients x TCGA protein-coding genes
  $SCRATCH/cptac/<cohort>/rna_file_choice.csv   file -> case, sample, kept or not

Login node (GDC API needs internet):
    python scripts/cptac/build_rna_matrix.py --cohort luad --tcga_cohort luad
"""
import argparse
import json
import os
import urllib.request

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TCGA_FOR = {"luad": "luad", "ccrcc": "kirc", "ucec": "ucec"}


def gdc_file_cases(file_ids):
    payload = {"filters": {"op": "in", "content": {"field": "file_id", "value": list(file_ids)}},
               "fields": "file_id,cases.submitter_id,cases.samples.sample_type,cases.samples.submitter_id",
               "format": "JSON", "size": str(len(file_ids) + 10)}
    req = urllib.request.Request("https://api.gdc.cancer.gov/files", data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        hits = json.load(r)["data"]["hits"]
    rows = []
    for h in hits:
        case = h["cases"][0]
        samples = [s for s in case.get("samples", []) if s.get("sample_type") == "Primary Tumor"]
        rows.append({"file_id": h["file_id"], "case_id": case["submitter_id"],
                     "sample": sorted(s["submitter_id"] for s in samples)[0] if samples else None})
    return pd.DataFrame(rows)


def read_star(path):
    df = pd.read_csv(path, sep="\t", comment="#", usecols=["gene_id", "gene_name", "gene_type", "tpm_unstranded"])
    return df[df.gene_id.str.startswith("ENSG")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=list(TCGA_FOR))
    a = ap.parse_args()
    tcga = TCGA_FOR[a.cohort]
    root = os.path.join(os.environ["SCRATCH"], "cptac", a.cohort)
    man = pd.read_csv(os.path.join(REPO, "manifests", "cptac", f"cptac_rna_{a.cohort}.txt"), sep="\t")
    cases = gdc_file_cases(man["id"])
    m = man.rename(columns={"id": "file_id"}).merge(cases, on="file_id", how="left")
    m = m[m["sample"].notna()].sort_values(["case_id", "sample", "file_id"])
    m["kept"] = ~m.duplicated("case_id", keep="first")
    m[["file_id", "filename", "case_id", "sample", "kept"]].to_csv(os.path.join(root, "rna_file_choice.csv"), index=False)
    keep = m[m.kept]
    print(f"{a.cohort}: {len(man)} files, {len(m)} primary tumour, {len(keep)} patients "
          f"({int((~m.kept).sum())} extra samples dropped)")

    tpm, names, types = {}, None, None
    for r in keep.itertuples():
        df = read_star(os.path.join(root, "rna", r.file_id, r.filename)).set_index("gene_id")
        tpm[r.case_id] = df["tpm_unstranded"]
        names, types = df["gene_name"], df["gene_type"]
    wide = pd.DataFrame(tpm).T  # patients x Ensembl ids
    # duplicate symbols: keep the Ensembl id with the highest mean TPM (TCGA rule)
    mean = wide.mean(axis=0)
    order = pd.DataFrame({"gid": wide.columns, "name": names.reindex(wide.columns).values,
                          "mean": mean.values}).sort_values("mean", ascending=False)
    kept_ids = order.drop_duplicates("name").set_index("name")["gid"]
    sym = wide[kept_ids.values]
    sym.columns = kept_ids.index

    hall_cols = pd.read_csv(os.path.join(REPO, "datasets_csv", "raw_rna_data", "hallmarks", tcga, "rna_clean.csv"),
                            index_col=0, nrows=0).columns
    missing = [g for g in hall_cols if g not in sym.columns]
    hall = np.log2(sym.reindex(columns=hall_cols).astype("float64") + 0.001).round(4)
    hall.to_csv(os.path.join(root, "rna_hallmarks.csv"))

    full_cols = pd.read_csv(f"/scratch/sadeniji/idl_exports/v1/rna_full_{tcga}.csv.gz", index_col=0, nrows=0).columns
    missing_full = [g for g in full_cols if g not in sym.columns]
    full = np.log2(sym.reindex(columns=full_cols).astype("float64") + 1.0).round(4)
    full.to_csv(os.path.join(root, "rna_full.csv.gz"), compression="gzip")
    print(f"{a.cohort}: Hallmark {len(hall_cols) - len(missing)}/{len(hall_cols)} genes found "
          f"(missing: {missing[:5]}), full {len(full_cols) - len(missing_full)}/{len(full_cols)}")


if __name__ == "__main__":
    main()
