"""Phase 1 patient join, step A2: RNA file -> patient map (GDC API, metadata only).

For every file_id in manifests/gdc_manifest_<cohort>_rna.txt, queries the GDC files
endpoint (POST, batches of <=500) for case/sample/aliquot identity, and writes
manifests/rna_file_map_<cohort>.csv with one row per (file, sample) pair:
    file_id, filename, case_id, sample_submitter_id, sample_type,
    aliquot_submitter_id, size

Deliberately does NOT write a local filesystem path into the committed CSV -- $RNA_ROOT
differs per person, so a path baked in here would be wrong for a teammate and a
personal-path leak besides. Downstream scripts (04, 05) re-derive the local path fresh
via common.local_rna_index() instead. This script still checks completeness against
$RNA_ROOT (every file should already be on disk, per the Phase 1 audit -- no new RNA
downloads needed), it just doesn't persist the paths it found.

Usage (from repo root):
    source scripts/narval/env.sh
    python scripts/data_prep/01_rna_file_map.py luad kirc ucec
"""
import csv
import json
import os
import sys
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import MANIFEST_DIR, local_rna_index  # noqa: E402

API = "https://api.gdc.cancer.gov"
BATCH_SIZE = 500


def gdc_post(endpoint, payload):
    req = urllib.request.Request(
        f"{API}/{endpoint}",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def load_manifest_file_ids(cohort):
    path = os.path.join(MANIFEST_DIR, f"gdc_manifest_{cohort}_rna.txt")
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows


def main(cohorts):
    if not os.environ.get("RNA_ROOT"):
        print("WARNING: $RNA_ROOT not set (source scripts/narval/env.sh) -- "
              "can't check local-file completeness.")

    fields = ",".join([
        "file_id", "file_name", "file_size",
        "cases.submitter_id",
        "cases.samples.submitter_id", "cases.samples.sample_type",
        "cases.samples.portions.analytes.aliquots.submitter_id",
    ])

    for cohort in cohorts:
        manifest_rows = load_manifest_file_ids(cohort)
        file_ids = [r["id"] for r in manifest_rows]
        filename_by_id = {r["id"]: r["filename"] for r in manifest_rows}
        local_index = local_rna_index(cohort)
        print(f"{cohort}: {len(file_ids)} file_ids from manifest, {len(local_index)} local .tsv files found under $RNA_ROOT")

        out_rows = []
        for i in range(0, len(file_ids), BATCH_SIZE):
            batch = file_ids[i:i + BATCH_SIZE]
            filters = {"op": "in", "content": {"field": "file_id", "value": batch}}
            res = gdc_post("files", {"filters": filters, "fields": fields, "size": len(batch)})
            hits = res["data"]["hits"]
            got_ids = {h["file_id"] for h in hits}
            missing = set(batch) - got_ids
            if missing:
                print(f"  WARNING: {len(missing)} file_id(s) in batch {i // BATCH_SIZE} not found by GDC API: {sorted(missing)[:5]}...")

            for h in hits:
                cases = h.get("cases", [])
                if len(cases) != 1:
                    print(f"  WARNING: file {h['file_id']} linked to {len(cases)} cases, skipping")
                    continue
                case = cases[0]
                case_id = case["submitter_id"]
                samples = case.get("samples", [{}])
                for s in samples:
                    aliquots = [a["submitter_id"] for p in s.get("portions", []) for a in p.get("analytes", [{}])[0].get("aliquots", [{}])] if s.get("portions") else []
                    filename = h.get("file_name") or filename_by_id.get(h["file_id"])
                    out_rows.append({
                        "file_id": h["file_id"],
                        "filename": filename,
                        "case_id": case_id,
                        "sample_submitter_id": s.get("submitter_id"),
                        "sample_type": s.get("sample_type"),
                        "aliquot_submitter_id": aliquots[0] if aliquots else None,
                        "size": h.get("file_size"),
                        "_has_local_file": filename in local_index,  # dropped before writing, see below
                    })

        n_local_missing = sum(1 for r in out_rows if not r["_has_local_file"])
        for r in out_rows:
            del r["_has_local_file"]
        out_path = os.path.join(MANIFEST_DIR, f"rna_file_map_{cohort}.csv")
        with open(out_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)
        n_primary = sum(1 for r in out_rows if r["sample_type"] == "Primary Tumor")
        print(f"{cohort}: {len(out_rows)} rows, {len(set(r['case_id'] for r in out_rows))} unique patients, "
              f"{n_primary} Primary Tumor rows, {n_local_missing} rows with no local file found -> {out_path}")


if __name__ == "__main__":
    main(sys.argv[1:] or ["luad", "kirc", "ucec"])
