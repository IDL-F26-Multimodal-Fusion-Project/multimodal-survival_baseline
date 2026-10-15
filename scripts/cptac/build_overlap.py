"""CPTAC overlap table -- Phase 1 CPTAC access check.

Combines the three metadata sources already queried (RNA via gdc_rna_query.py,
clinical/survival via gdc_clinical_query.py, slide patient lists via
idc_slides_query.py) into manifests/cptac/cptac_overlap.csv -- one row per cohort.

Patient IDs are compared as the bare CPTAC case ID (e.g. "C3L-01032"), which is the
same ID in GDC, PDC and IDC/TCIA per the task's own premise -- no barcode-prefix
matching needed (unlike TCGA's 12-character case_id convention).

Usage (from repo root, after the other scripts/cptac/ scripts have produced their
manifests/cptac/ outputs):
    python scripts/cptac/build_overlap.py
"""
import csv
import glob
import json
import os
from statistics import median

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MANIFEST_DIR = os.path.join(REPO_ROOT, "manifests", "cptac")
COHORTS = ["luad", "ccrcc", "ucec"]


def rna_size_gb(cohort):
    """cptac_rna_<cohort>.txt is a gdc-client manifest (id/filename/md5/size/state,
    no case_id column, to match gdc-client's expected format) -- just sum file sizes
    here. Patient IDs come from the cptac_rna_patients_<cohort>.txt sidecar instead."""
    path = os.path.join(MANIFEST_DIR, f"cptac_rna_{cohort}.txt")
    if not os.path.exists(path):
        return 0.0
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return sum(int(r["size"]) for r in rows) / 1e9


def rna_patient_ids(cohort):
    path = os.path.join(MANIFEST_DIR, f"cptac_rna_patients_{cohort}.txt")
    if not os.path.exists(path):
        return set()
    with open(path) as fh:
        return {line.strip() for line in fh if line.strip()}


def clinical_rows(cohort):
    path = os.path.join(MANIFEST_DIR, f"cptac_clinical_{cohort}.csv")
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return list(csv.DictReader(fh))


def slide_summary(cohort):
    path = os.path.join(MANIFEST_DIR, "cptac_slides_summary.json")
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        all_summ = json.load(fh)
    return all_summ.get(cohort, {})


def main():
    out_rows = []
    for cohort in COHORTS:
        rna_gb = rna_size_gb(cohort)
        rna_ids = rna_patient_ids(cohort)
        clin_rows = clinical_rows(cohort)
        clin_by_id = {r["case_id"]: r for r in clin_rows}
        survival_ids = {
            r["case_id"] for r in clin_rows
            if r.get("os_days") not in (None, "", "None") and r.get("event") not in (None, "", "None")
        }
        slides = slide_summary(cohort)
        slide_ids = set(slides.get("tumor_patient_ids", []))

        overlap_ids = rna_ids & survival_ids & slide_ids
        deaths_overlap = sum(1 for pid in overlap_ids if clin_by_id.get(pid, {}).get("event") == "1")
        censoring_rate_overlap = (
            round(1 - deaths_overlap / len(overlap_ids), 3) if overlap_ids else None
        )
        followups_overlap = [
            float(clin_by_id[pid]["os_days"]) for pid in overlap_ids
            if clin_by_id.get(pid, {}).get("os_days") not in (None, "", "None")
        ]
        median_followup = round(median(followups_overlap), 1) if followups_overlap else None

        out_rows.append({
            "cohort": cohort,
            "rna_patients": len(rna_ids),
            "slide_patients": slides.get("n_patients"),
            "n_slides": slides.get("n_slides"),
            "slides_total_GB": slides.get("total_gb"),
            "survival_patients": len(survival_ids),
            "overlap_all3": len(overlap_ids),
            "deaths_all3": deaths_overlap,
            "censoring_rate": censoring_rate_overlap,
            "median_followup_days": median_followup,
            "rna_download_GB": round(rna_gb, 3),
        })

    out_path = os.path.join(MANIFEST_DIR, "cptac_overlap.csv")
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    for row in out_rows:
        print(row)
    print(f"\n-> {out_path}")


if __name__ == "__main__":
    main()
