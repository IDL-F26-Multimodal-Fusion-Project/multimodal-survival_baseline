"""CPTAC slides (IDC) query + test download -- Phase 1 CPTAC access check.

Run inside the throwaway idc-index venv (NOT the team venv -- see hard rules):
    module load StdEnv/2023 python/3.11 arrow/18.1.0
    source "$SCRATCH/venvs/idc/bin/activate"
    python scripts/cptac/idc_slides_query.py            # counts only
    python scripts/cptac/idc_slides_query.py --download # + 2 tumor slides/cohort

Why arrow/18.1.0 must be loaded BEFORE activating the venv: idc-index depends on
pyarrow, which has no prebuilt wheel for this Python build and fails to compile from
source without it; the Arrow module ships a working pyarrow as an extension instead
(see scripts/narval/setup_env.sh's pandas/scipy/sympy note for the same pattern with
scipy-stack). Installed into the venv (not the team one) with:
    virtualenv --no-download $SCRATCH/venvs/idc && source $SCRATCH/venvs/idc/bin/activate
    pip install idc-index

Finds the slide-microscopy (Modality == "SM") series for collections cptac_luad,
cptac_ccrcc, cptac_ucec, and tells tumor from normal-adjacent via the DICOM-coded
`primaryAnatomicStructureModifier_CodeMeaning` field in idc-index's sm_index table
(values "Neoplasm, Primary" / "Normal" -- not a guess, not a filename heuristic;
cross-checked against SeriesDescription, "HE tumor" / "HE normal", which agrees on
every row). Collection IDs are also cross-checked against the RNA/clinical cohort
assignment in cohort_rules.py (same primary_diagnosis-driven split: cptac_lscc is a
separate IDC collection from cptac_luad, so no squamous-cell mixing).

Writes manifests/cptac/cptac_slides_summary.json (per cohort: n_patients, n_slides,
total_gb, tumor/normal counts, and tumor_patient_ids -- used by build_overlap.py).
With --download, also pulls the 2 smallest tumor series per cohort (6 total) into
$SLIDES_ROOT/cptac_test/<cohort>/ -- smallest, to keep this login-node-friendly, not
because size correlates with anything else.
"""
import argparse
import json
import os

from idc_index import IDCClient

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(REPO_ROOT, "manifests", "cptac")
COLLECTIONS = {"luad": "cptac_luad", "ccrcc": "cptac_ccrcc", "ucec": "cptac_ucec"}
TUMOR_CODE = "Neoplasm, Primary"
NORMAL_CODE = "Normal"
N_DOWNLOAD_PER_COHORT = 2


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--download", action="store_true", help="also download 2 tumor slides per cohort")
    p.add_argument("--slides_root", default=os.environ.get("SLIDES_ROOT"))
    args = p.parse_args()

    client = IDCClient()
    client.fetch_index("sm_index")
    idx = client.index

    summary = {}
    for cohort, collection_id in COLLECTIONS.items():
        sub = idx[(idx.collection_id == collection_id) & (idx.Modality == "SM")].copy()
        merged = sub.merge(client.sm_index, on="SeriesInstanceUID", how="left")
        is_tumor = merged["primaryAnatomicStructureModifier_CodeMeaning"] == TUMOR_CODE
        is_normal = merged["primaryAnatomicStructureModifier_CodeMeaning"] == NORMAL_CODE

        tumor_df = merged[is_tumor]
        summary[cohort] = {
            "idc_collection_id": collection_id,
            "n_patients": int(merged.PatientID.nunique()),
            "n_slides": int(len(merged)),
            "total_gb": round(merged.series_size_MB.sum() / 1000, 1),
            "n_tumor_slides": int(is_tumor.sum()),
            "n_normal_slides": int(is_normal.sum()),
            "n_unlabeled_slides": int(len(merged) - is_tumor.sum() - is_normal.sum()),
            "tumor_patient_ids": sorted(tumor_df.PatientID.unique().tolist()),
        }
        print(f"{cohort} ({collection_id}): {summary[cohort]['n_patients']} patients, "
              f"{summary[cohort]['n_slides']} SM slides, {summary[cohort]['total_gb']} GB "
              f"({summary[cohort]['n_tumor_slides']} tumor / {summary[cohort]['n_normal_slides']} normal / "
              f"{summary[cohort]['n_unlabeled_slides']} unlabeled)")

        if args.download:
            if not args.slides_root:
                raise SystemExit("--download needs $SLIDES_ROOT set (source scripts/narval/env.sh first, "
                                  "or pass --slides_root)")
            pick = tumor_df.nsmallest(N_DOWNLOAD_PER_COHORT, "series_size_MB")
            out_dir = os.path.join(args.slides_root, "cptac_test", cohort)
            os.makedirs(out_dir, exist_ok=True)
            for _, row in pick.iterrows():
                print(f"  downloading {row.SeriesInstanceUID} ({row.series_size_MB:.0f} MB) -> {out_dir}")
                client.download_dicom_series(
                    row.SeriesInstanceUID, out_dir,
                    dirTemplate="%PatientID_%SeriesInstanceUID",
                )

    out_path = os.path.join(OUT_DIR, "cptac_slides_summary.json")
    with open(out_path, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"\n-> {out_path}")


if __name__ == "__main__":
    main()
