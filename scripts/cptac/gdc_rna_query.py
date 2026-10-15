"""CPTAC RNA-seq (GDC) metadata query -- Phase 1 CPTAC access check.

Queries the GDC files endpoint for CPTAC-3's RNA-seq gene expression files, assigns
each file's case to LUAD / CCRCC / UCEC (or "other", for the many CPTAC-3 cancer types
that aren't ours), keeps primary-tumor samples only, and writes one gdc-client-format
manifest per cohort. Does NOT download any file content -- metadata only.

CPTAC-3 is a pan-cancer cohort (lung, kidney, uterus, brain, skin, pancreas, stomach,
leukemia, head & neck, ...), and lung/kidney both contain more than one cancer type, so
primary_site alone is not enough:
  LUAD:  primary_site "bronchus and lung" AND primary_diagnosis "adenocarcinoma, nos"
         (excludes "squamous cell carcinoma, nos" = CPTAC-LSCC, a different cohort)
  CCRCC: primary_site "kidney" AND primary_diagnosis "renal cell carcinoma, nos"
         (excludes papillary/chromophobe RCC, oncocytoma, angiomyolipoma -- distinct
         kidney tumor types also present in CPTAC-3's kidney cases)
  UCEC:  primary_site "uterus, nos" AND primary_diagnosis in
         {"endometrioid adenocarcinoma, nos", "adenocarcinoma, nos"}
This matches the project's actual cohort design (CPTAC-LUAD, CPTAC-CCRCC, CPTAC-UCEC are
each a single-histology sub-study of CPTAC-3) -- cross-checked against IDC collection
membership in idc_slides_query.py's output; see docs/cptac_access.md for the result.

Usage (from repo root):
    python scripts/cptac/gdc_rna_query.py
Writes manifests/cptac/cptac_rna_<cohort>.txt (tab-separated: id, filename, md5, size,
state -- the same format as manifests/gdc_manifest_<cohort>_rna.txt) and prints a
per-cohort summary. Network: GDC API only (JSON metadata), no file downloads.
"""
import json
import os
import sys
import urllib.request
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_rules import assign_cohort  # noqa: E402

API = "https://api.gdc.cancer.gov"
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(REPO_ROOT, "manifests", "cptac")


def gdc_post(endpoint, payload):
    req = urllib.request.Request(
        f"{API}/{endpoint}",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def fetch_all_files():
    filters = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": ["CPTAC-3"]}},
            {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
            {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
        ],
    }
    fields = ",".join([
        "file_id", "file_name", "md5sum", "file_size", "state",
        "analysis.workflow_version",
        "cases.submitter_id", "cases.primary_site",
        "cases.diagnoses.primary_diagnosis",
        "cases.samples.sample_type",
    ])
    hits, frm, size = [], 0, 2000
    while True:
        res = gdc_post("files", {"filters": filters, "fields": fields, "size": size, "from": frm})
        page = res["data"]["hits"]
        hits += page
        total = res["data"]["pagination"]["total"]
        frm += size
        if frm >= total:
            break
    return hits


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    hits = fetch_all_files()
    print(f"CPTAC-3 STAR-Counts gene expression files (all cancer types, all sample types): {len(hits)}")

    by_cohort = defaultdict(list)
    workflow_versions = set()
    skipped_non_tumor = 0
    skipped_other_cohort = 0
    skipped_multi_case = 0

    for h in hits:
        cases = h.get("cases", [])
        if len(cases) != 1:
            skipped_multi_case += 1
            continue
        case = cases[0]
        diagnoses = case.get("diagnoses", [{}])
        primary_diagnosis = diagnoses[0].get("primary_diagnosis") if diagnoses else None
        cohort = assign_cohort(case.get("primary_site"), primary_diagnosis)
        if cohort is None:
            skipped_other_cohort += 1
            continue
        samples = case.get("samples", [{}])
        sample_types = {s.get("sample_type") for s in samples}
        if "Primary Tumor" not in sample_types:
            skipped_non_tumor += 1
            continue
        workflow_versions.add(h["analysis"]["workflow_version"])
        by_cohort[cohort].append({
            "id": h["file_id"], "filename": h["file_name"], "md5": h["md5sum"],
            "size": h["file_size"], "state": h["state"],
            "case_id": case["submitter_id"],
        })

    print(f"workflow_version hash(es) seen: {sorted(workflow_versions)}")
    print("NOTE: compare against manifests/*_rna.txt's TCGA workflow_version by hand if needed --")
    print("      this script only confirms workflow_type matches ('STAR - Counts'); see docs/cptac_access.md")
    print(f"skipped (not primary tumor): {skipped_non_tumor}, "
          f"(other CPTAC-3 cancer type): {skipped_other_cohort}, "
          f"(file linked to != 1 case): {skipped_multi_case}")

    summary = {}
    for cohort, files in sorted(by_cohort.items()):
        patients = sorted({f["case_id"] for f in files})
        total_gb = sum(f["size"] for f in files) / 1e9
        out_path = os.path.join(OUT_DIR, f"cptac_rna_{cohort}.txt")
        with open(out_path, "w") as fh:
            fh.write("id\tfilename\tmd5\tsize\tstate\n")
            for f in files:
                fh.write(f"{f['id']}\t{f['filename']}\t{f['md5']}\t{f['size']}\t{f['state']}\n")
        # sidecar: one case_id per line, so build_overlap.py doesn't have to re-derive
        # the patient set from the manifest (which has no case_id column, to match
        # gdc-client's expected format).
        patients_path = os.path.join(OUT_DIR, f"cptac_rna_patients_{cohort}.txt")
        with open(patients_path, "w") as fh:
            fh.write("\n".join(patients) + "\n")
        summary[cohort] = {"n_files": len(files), "n_patients": len(patients), "size_gb": round(total_gb, 3)}
        print(f"{cohort}: {len(files)} primary-tumor RNA files, {len(patients)} patients, "
              f"{total_gb:.2f} GB -> {out_path}")

    return summary


if __name__ == "__main__":
    main()
