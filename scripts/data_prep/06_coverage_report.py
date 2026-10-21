"""Phase 1 patient join, step B6: Hallmark (and combine) pathway coverage report.

For each of the 50 Hallmark pathways (datasets_csv/metadata/hallmarks_signatures.csv)
and 331 combine pathways (combine_signatures.csv), reports how many of its genes are
actually present in our cohorts' GENCODE v36 data (union of luad/kirc/ucec's
deduplicated gene-symbol sets, cached by 05_build_rna_matrix.py).

Does NOT edit the signature files, and does NOT guess whether a missing gene is a
renamed/alias symbol -- checking that against HGNC/genenames.org would need a network
call outside this task's authorized scope (GDC API + the named small public files), so
any missing genes are listed by name as an open question instead.

Usage (from repo root, after 05):
    source scripts/narval/env.sh
    python scripts/data_prep/06_coverage_report.py
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import MANIFEST_DIR, REPO_ROOT  # noqa: E402

CACHE_DIR = os.path.join(os.environ.get("SCRATCH", "/tmp"), "data_prep_cache")
COHORTS = ["luad", "kirc", "ucec"]


def our_gene_universe():
    genes = set()
    for cohort in COHORTS:
        path = os.path.join(CACHE_DIR, f"{cohort}_tpm_dedup.csv.gz")
        cols = pd.read_csv(path, index_col=0, nrows=0).columns
        genes |= set(cols)
    return genes


def report(sig_path, name, universe):
    sig = pd.read_csv(sig_path)
    rows = []
    for pathway in sig.columns:
        genes = sig[pathway].dropna().unique().tolist()
        present = [g for g in genes if g in universe]
        missing = [g for g in genes if g not in universe]
        rows.append({
            "gene_set": name, "pathway": pathway,
            "n_genes": len(genes), "n_present": len(present), "n_missing": len(missing),
            "missing_genes": ";".join(missing),
        })
    return pd.DataFrame(rows)


def main():
    universe = our_gene_universe()
    print(f"gene universe (union of luad/kirc/ucec deduplicated symbols): {len(universe)} genes")

    hallmarks = report(os.path.join(REPO_ROOT, "datasets_csv", "metadata", "hallmarks_signatures.csv"),
                        "hallmarks", universe)
    combine = report(os.path.join(REPO_ROOT, "datasets_csv", "metadata", "combine_signatures.csv"),
                      "combine", universe)
    full = pd.concat([hallmarks, combine], ignore_index=True)
    out_path = os.path.join(MANIFEST_DIR, "pathway_coverage_report.csv")
    full.to_csv(out_path, index=False)

    zero_gene_pathways = full[full["n_present"] == 0]
    any_missing = full[full["n_missing"] > 0]
    print(f"hallmarks: {len(hallmarks)} pathways, {hallmarks['n_missing'].sum()} total missing-gene instances, "
          f"{(hallmarks['n_present']==0).sum()} pathways with ZERO genes present")
    print(f"combine:   {len(combine)} pathways, {combine['n_missing'].sum()} total missing-gene instances, "
          f"{(combine['n_present']==0).sum()} pathways with ZERO genes present")
    if len(zero_gene_pathways):
        print("\nWARNING -- pathways with zero genes present (would get omic_size=0):")
        print(zero_gene_pathways[["gene_set", "pathway", "n_genes"]].to_string(index=False))
    if len(any_missing):
        all_missing = sorted({g for row in any_missing["missing_genes"] for g in row.split(";") if g})
        print(f"\n{len(all_missing)} unique gene symbols missing from our data across all pathways "
              f"(not checked against HGNC aliases -- see docs/patient_join.md open questions): {all_missing[:30]}"
              + (" ..." if len(all_missing) > 30 else ""))
    else:
        print("\nNo missing genes in any pathway -- no alias-checking needed.")
    print(f"\n-> {out_path}")


if __name__ == "__main__":
    main()
