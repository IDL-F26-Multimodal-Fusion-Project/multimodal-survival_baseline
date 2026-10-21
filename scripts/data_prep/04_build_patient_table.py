"""Phase 1 patient join, step A5-A6: frozen patient table + per-cohort metadata/clinical CSVs.

Combines manifests/slide_map_<cohort>.csv, manifests/rna_file_map_<cohort>.csv and
manifests/tcga_cdr_<cohort>.csv (outputs of scripts 01-03) into:
  - manifests/patient_table_v1.csv -- one row per patient, union of luad/kirc/ucec,
    every column listed in the task (cohort, case_id, site, os/dss/pfi months+event+
    censorship, age, is_female, stage, grade, n_slides, has_slide, rna_file_id,
    has_rna, has_survival, in_final_cohort, exclusion_reason).
  - datasets_csv/metadata/tcga_<cohort>.csv and
    datasets_csv/clinical_data/tcga_<cohort>_clinical.csv, in the exact blca schema,
    for in_final_cohort patients only.

Eligibility (in_final_cohort): >=1 primary-tumor slide, AND a chosen primary-tumor RNA
file (see common.pick_best_primary_tumor_file for ties), AND valid OS survival (OS and
OS.time both present, OS.time > 0). OS is used as the gating endpoint because the task
explicitly calls it "the main endpoint" -- note this repo's existing scripts
(run_omics_baseline.py, wsi_pipeline) default --label_col to survival_months_dss, not
OS, for the 5 already-built cohorts; flagged as an open question in docs/patient_join.md
rather than silently picked one way.

Usage (from repo root, after 01/02/03):
    source scripts/narval/env.sh
    python scripts/data_prep/04_build_patient_table.py
"""
import hashlib
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (MANIFEST_DIR, REPO_ROOT, clean_cdr_value,  # noqa: E402
                     local_rna_index, pick_best_primary_tumor_file)

COHORTS = {"luad": "LUAD", "kirc": "KIRC", "ucec": "UCEC"}
ONCOTREE_CODE = {"luad": "LUAD", "kirc": "CCRCC", "ucec": "UCEC"}


def load_sources(cohort):
    # sample_type_code ("01") must stay a string -- otherwise pandas infers int64 and
    # strips the leading zero, silently breaking the "== '01'" primary-tumor filter.
    slides = pd.read_csv(os.path.join(MANIFEST_DIR, f"slide_map_{cohort}.csv"),
                          dtype={"sample_type_code": str, "site": str})
    rna = pd.read_csv(os.path.join(MANIFEST_DIR, f"rna_file_map_{cohort}.csv"))
    cdr = pd.read_csv(os.path.join(MANIFEST_DIR, f"tcga_cdr_{cohort}.csv"))
    return slides, rna, cdr


def endpoint_fields(row, event_col, time_col):
    event = clean_cdr_value(row.get(event_col))
    time = clean_cdr_value(row.get(time_col))
    if event is None or time is None:
        return None, None, None
    time = float(time)
    if time <= 0:
        return None, None, None
    months = time / 30.0
    event = int(event)
    censorship = 1 - event
    return months, event, censorship


def build_cohort(cohort, dup_log):
    slides, rna, cdr = load_sources(cohort)

    primary_slides = slides[slides["sample_type_code"] == "01"].copy()
    n_slides_by_patient = primary_slides.groupby("case_id").size().to_dict()

    rna_primary = rna[rna["sample_type"] == "Primary Tumor"].copy()
    # local_path isn't in the committed manifest (see common.local_rna_index's
    # docstring) -- only needed here, as the final duplicate-resolution tie-break.
    local_paths = local_rna_index(cohort)
    chosen_rna = {}
    for case_id, group in rna_primary.groupby("case_id"):
        cands = group.to_dict("records")
        if len(cands) == 1:
            chosen_rna[case_id] = cands[0]
        else:
            for c in cands:
                c["local_path"] = local_paths.get(c["filename"])
            chosen, reason = pick_best_primary_tumor_file(cands)
            chosen_rna[case_id] = chosen
            dup_log.append({
                "cohort": cohort, "case_id": case_id,
                "n_candidates": len(cands),
                "candidate_aliquots": ";".join(c["aliquot_submitter_id"] for c in cands),
                "chosen_file_id": chosen["file_id"],
                "chosen_aliquot": chosen["aliquot_submitter_id"],
                "reason": reason,
            })

    cdr = cdr.set_index("bcr_patient_barcode")

    all_patients = sorted(set(n_slides_by_patient) | set(chosen_rna) | set(cdr.index))
    rows = []
    for case_id in all_patients:
        site = case_id.split("-")[1] if case_id.count("-") >= 2 else None
        n_slides = int(n_slides_by_patient.get(case_id, 0))
        has_slide = n_slides > 0
        rna_row = chosen_rna.get(case_id)
        has_rna = rna_row is not None
        rna_file_id = rna_row["file_id"] if has_rna else None

        os_months = os_event = os_cens = dss_months = dss_event = dss_cens = None
        pfi_months = pfi_event = pfi_cens = age = is_female = stage = grade = None
        if case_id in cdr.index:
            c = cdr.loc[case_id]
            os_months, os_event, os_cens = endpoint_fields(c, "OS", "OS.time")
            dss_months, dss_event, dss_cens = endpoint_fields(c, "DSS", "DSS.time")
            pfi_months, pfi_event, pfi_cens = endpoint_fields(c, "PFI", "PFI.time")
            age = clean_cdr_value(c.get("age_at_initial_pathologic_diagnosis"))
            gender = clean_cdr_value(c.get("gender"))
            is_female = int(gender == "FEMALE") if gender is not None else None
            stage = clean_cdr_value(c.get("ajcc_pathologic_tumor_stage")) or clean_cdr_value(c.get("clinical_stage"))
            grade = clean_cdr_value(c.get("histological_grade"))

        has_survival = os_months is not None and os_event is not None
        in_final_cohort = has_slide and has_rna and has_survival

        reasons = []
        if not has_slide:
            reasons.append("no primary-tumor slide")
        if not has_rna:
            reasons.append("no primary-tumor RNA file")
        if not has_survival:
            reasons.append("no valid OS survival (missing or time<=0)")

        rows.append({
            "cohort": cohort, "case_id": case_id, "site": site,
            "os_months": os_months, "os_event": os_event, "censorship": os_cens,
            "dss_months": dss_months, "dss_event": dss_event, "censorship_dss": dss_cens,
            "pfi_months": pfi_months, "pfi_event": pfi_event, "censorship_pfi": pfi_cens,
            "age": age, "is_female": is_female, "stage": stage, "grade": grade,
            "n_slides": n_slides, "has_slide": has_slide,
            "rna_file_id": rna_file_id, "has_rna": has_rna,
            "has_survival": has_survival, "in_final_cohort": in_final_cohort,
            "exclusion_reason": "; ".join(reasons) if reasons else None,
        })

    return pd.DataFrame(rows), primary_slides


def write_cohort_outputs(cohort, patient_df, primary_slides):
    final = patient_df[patient_df["in_final_cohort"]].copy()

    # metadata: one row per slide (blca schema, DSS used as the per-slide endpoint
    # columns' name only -- the CSV carries all three endpoints regardless)
    meta_rows = []
    final_slides = primary_slides[primary_slides["case_id"].isin(final["case_id"])]
    final_by_id = final.set_index("case_id")
    for _, srow in final_slides.iterrows():
        p = final_by_id.loc[srow["case_id"]]
        meta_rows.append({
            "case_id": srow["case_id"],
            "slide_id": srow["slide_id"],
            "age": p["age"],
            "site": srow["site"],
            "survival_months": p["os_months"],
            "survival_months_dss": p["dss_months"],
            "survival_months_pfi": p["pfi_months"],
            "censorship": p["censorship"],
            "censorship_dss": p["censorship_dss"],
            "censorship_pfi": p["censorship_pfi"],
            "is_female": p["is_female"],
            "oncotree_code": ONCOTREE_CODE[cohort],
            "train": 1.0,
        })
    meta_df = pd.DataFrame(meta_rows)
    meta_path = os.path.join(REPO_ROOT, "datasets_csv", "metadata", f"tcga_{cohort}.csv")
    meta_df.to_csv(meta_path)

    clinical_df = final[["case_id", "stage", "grade"]].copy()
    clinical_df["subtype"] = pd.NA  # TCGA-CDR has no generic "subtype" field; see docs/patient_join.md
    clinical_path = os.path.join(REPO_ROOT, "datasets_csv", "clinical_data", f"tcga_{cohort}_clinical.csv")
    clinical_df.to_csv(clinical_path)

    return meta_df, clinical_df


def main():
    os.makedirs(os.path.join(REPO_ROOT, "datasets_csv", "metadata"), exist_ok=True)
    os.makedirs(os.path.join(REPO_ROOT, "datasets_csv", "clinical_data"), exist_ok=True)

    dup_log = []
    all_patient_dfs = []
    for cohort in COHORTS:
        patient_df, primary_slides = build_cohort(cohort, dup_log)
        meta_df, clinical_df = write_cohort_outputs(cohort, patient_df, primary_slides)
        all_patient_dfs.append(patient_df)
        n_final = patient_df["in_final_cohort"].sum()
        print(f"{cohort}: {len(patient_df)} patients total, {n_final} in_final_cohort "
              f"-> {len(meta_df)} slide rows, {len(clinical_df)} clinical rows")

    patient_table = pd.concat(all_patient_dfs, ignore_index=True)
    table_path = os.path.join(MANIFEST_DIR, "patient_table_v1.csv")
    patient_table.to_csv(table_path, index=False)
    with open(table_path, "rb") as fh:
        md5 = hashlib.md5(fh.read()).hexdigest()
    print(f"\npatient_table_v1.csv: {len(patient_table)} rows, md5={md5} -> {table_path}")

    dup_log_df = pd.DataFrame(dup_log)
    dup_log_path = os.path.join(MANIFEST_DIR, "rna_duplicate_resolution_log.csv")
    dup_log_df.to_csv(dup_log_path, index=False)
    print(f"duplicate RNA sample resolutions logged: {len(dup_log_df)} -> {dup_log_path}")


if __name__ == "__main__":
    main()
