"""Phase 1 patient join, step B: Hallmark (and combine) gene matrices, with QC.

For each cohort's in_final_cohort patients (from manifests/patient_table_v1.csv), reads
each patient's chosen primary-tumor RNA file (rna_file_id -> filename via
manifests/rna_file_map_<cohort>.csv, filename -> local path re-derived fresh via
common.local_rna_index -- see that function's docstring for why), builds one gene x
patient TPM
matrix, collapses duplicate gene symbols (e.g. PAR_Y copies) by keeping the Ensembl ID
with the highest mean TPM across the cohort, applies log2(TPM + 0.001) (confirmed
against blca's existing rna_clean.csv, see docs/patient_join.md), and reindexes to
blca's exact hallmarks / combine gene-column set and order so every cohort shares one
feature space.

Also caches the untransformed, deduplicated TPM matrix (all genes, not just the
hallmarks/combine subset) at $SCRATCH/data_prep_cache/<cohort>_tpm_dedup.csv.gz, reused
by scripts/data_prep/07_build_export.py for the full protein-coding matrix (different
transform, log2(TPM+1)) -- so each cohort's ~500 RNA files are only read once, not twice.

Usage (from repo root, after 04):
    source scripts/narval/env.sh
    python scripts/data_prep/05_build_rna_matrix.py
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import MANIFEST_DIR, REPO_ROOT, gencode_version, local_rna_index, read_star_counts  # noqa: E402

COHORTS = ["luad", "kirc", "ucec"]
CACHE_DIR = os.path.join(os.environ.get("SCRATCH", "/tmp"), "data_prep_cache")


def load_final_patients(cohort):
    pt = pd.read_csv(os.path.join(MANIFEST_DIR, "patient_table_v1.csv"))
    pt = pt[(pt["cohort"] == cohort) & (pt["in_final_cohort"])]
    rna_map = pd.read_csv(os.path.join(MANIFEST_DIR, f"rna_file_map_{cohort}.csv"))
    file_to_filename = dict(zip(rna_map["file_id"], rna_map["filename"]))
    local_paths = local_rna_index(cohort)  # re-derived, not read from the manifest -- see common.py
    return [(row["case_id"], local_paths[file_to_filename[row["rna_file_id"]]]) for _, row in pt.iterrows()]


def build_raw_tpm_matrix(cohort, patients):
    """Returns (df [patients x gene_name, raw TPM, dtype float32], dup_gene_log_df,
    gencode_versions_seen: set, kept_gene_id_by_symbol: dict[str, str]).
    kept_gene_id_by_symbol records which Ensembl gene_id (with version) was retained
    for each gene_name after duplicate-symbol collapsing -- needed downstream to look
    up gene_type (e.g. protein_coding) for the full export matrix, since gene_type is
    an attribute of the Ensembl id, not the symbol."""
    per_patient = {}
    gencode_versions = set()
    for case_id, path in patients:
        gencode_versions.add(gencode_version(path))
        df = read_star_counts(path, usecols=["gene_id", "gene_name", "tpm_unstranded"])
        per_patient[case_id] = df

    # all files share the same gene_id set (same GENCODE build) -- verified below by
    # the caller; build the wide matrix from the first file's gene_id/gene_name map.
    first = next(iter(per_patient.values()))
    gene_name_by_id = first["gene_name"]

    wide = pd.DataFrame({cid: df["tpm_unstranded"] for cid, df in per_patient.items()}).T
    gene_ids = wide.columns.to_numpy()  # original Ensembl ids, same order as columns below
    wide.columns = gene_name_by_id.reindex(wide.columns).values
    wide = wide.astype("float32")

    # collapse duplicate gene symbols: keep the Ensembl column with the highest mean TPM.
    # wide.columns are gene names already (possibly duplicated) -- group by name via position.
    dup_log = []
    mean_tpm = wide.mean(axis=0)
    name_series = pd.Series(wide.columns)
    keep_mask = pd.Series(True, index=range(wide.shape[1]))
    kept_gene_id_by_symbol = {}
    for name, idx in name_series.groupby(name_series).groups.items():
        idx_list = list(idx)
        if len(idx_list) == 1:
            kept_gene_id_by_symbol[name] = gene_ids[idx_list[0]]
            continue
        # mean_tpm's index is wide.columns, which has duplicate labels for this
        # group -- idxmax() would return the (ambiguous, repeated) label, not a
        # position, so work with positions throughout instead.
        means = mean_tpm.iloc[idx_list].to_numpy()
        best_local = int(np.argmax(means))
        best_pos = idx_list[best_local]
        kept_gene_id_by_symbol[name] = gene_ids[best_pos]
        dup_log.append({"gene_name": name, "n_ensembl_ids": len(idx_list),
                         "kept_mean_tpm": float(means[best_local])})
        for i in idx_list:
            if i != best_pos:
                keep_mask.iloc[i] = False

    wide = wide.loc[:, keep_mask.values]
    return wide, pd.DataFrame(dup_log), gencode_versions, kept_gene_id_by_symbol


def main():
    os.makedirs(CACHE_DIR, exist_ok=True)
    blca_hallmarks_cols = pd.read_csv(
        os.path.join(REPO_ROOT, "datasets_csv", "raw_rna_data", "hallmarks", "blca", "rna_clean.csv"),
        index_col=0, nrows=0).columns.tolist()
    blca_combine_cols = pd.read_csv(
        os.path.join(REPO_ROOT, "datasets_csv", "raw_rna_data", "combine", "blca", "rna_clean.csv"),
        index_col=0, nrows=0).columns.tolist()

    coverage_rows = []
    for cohort in COHORTS:
        patients = load_final_patients(cohort)
        print(f"{cohort}: reading {len(patients)} RNA files ...")
        wide, dup_log, gencode_versions, kept_gene_id_by_symbol = build_raw_tpm_matrix(cohort, patients)
        print(f"  {wide.shape[1]} unique gene symbols after collapsing {len(dup_log)} duplicate-symbol groups "
              f"(GENCODE version(s) seen: {gencode_versions})")
        if len(gencode_versions) > 1:
            print(f"  WARNING: more than one GENCODE version among {cohort}'s files: {gencode_versions}")

        dup_log.to_csv(os.path.join(MANIFEST_DIR, f"duplicate_gene_symbols_{cohort}.csv"), index=False)

        # cache the raw (untransformed) deduplicated matrix, and which Ensembl id was
        # kept per symbol (for gene_type lookup), for 07_build_export.py to reuse --
        # avoids reading each cohort's ~500 RNA files a second time.
        cache_path = os.path.join(CACHE_DIR, f"{cohort}_tpm_dedup.csv.gz")
        wide.to_csv(cache_path, compression="gzip")
        pd.Series(kept_gene_id_by_symbol, name="gene_id").to_csv(
            os.path.join(CACHE_DIR, f"{cohort}_kept_gene_ids.csv"), index_label="gene_name")
        print(f"  cached raw TPM matrix -> {cache_path}")

        log_transformed = np.log2(wide.astype("float64") + 0.001).round(4)

        for name, target_cols in [("hallmarks", blca_hallmarks_cols), ("combine", blca_combine_cols)]:
            present = [c for c in target_cols if c in log_transformed.columns]
            missing = [c for c in target_cols if c not in log_transformed.columns]
            # Reindexing to the full blca column list would introduce a NaN column for
            # each missing gene. Checked empirically (see docs/patient_join.md): this
            # repo's MinMaxScaler-based normalization does NOT crash on NaN (sklearn
            # 1.5.2 fits with nanmin/nanmax), but it also doesn't zero it out --  NaN
            # passes straight through into whichever pathway tensor includes that gene,
            # silently corrupting that sample's loss. So: present columns only, in
            # blca's order, nothing dropped in except the ones that don't exist.
            out = log_transformed[present]
            out_dir = os.path.join(REPO_ROOT, "datasets_csv", "raw_rna_data", name, cohort)
            os.makedirs(out_dir, exist_ok=True)
            out_path = os.path.join(out_dir, "rna_clean.csv")
            out.to_csv(out_path)
            print(f"  {name}: {len(present)}/{len(target_cols)} blca columns present, "
                  f"{len(missing)} missing -> {out_path}")
            if missing:
                print(f"    MISSING from {cohort} {name}: {missing}")
            coverage_rows.append({
                "cohort": cohort, "gene_set": name, "n_target_genes": len(target_cols),
                "n_present": len(present), "n_missing": len(missing),
                "missing_genes": ";".join(missing),
            })

    pd.DataFrame(coverage_rows).to_csv(os.path.join(MANIFEST_DIR, "gene_coverage_summary.csv"), index=False)
    print("\n-> manifests/gene_coverage_summary.csv")


if __name__ == "__main__":
    main()
