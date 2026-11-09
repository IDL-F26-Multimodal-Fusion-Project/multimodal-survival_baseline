"""CPTAC RNA-seq (GDC) download -- Phase 5 CPTAC download.

Reads a manifests/cptac/cptac_rna_<cohort>.txt manifest (gdc-client format: id, filename,
md5, size, state -- written by scripts/cptac/gdc_rna_query.py) and fetches each file's
content from the GDC data API (metadata-only in Phase 1; this is the first script in this
repo that actually downloads RNA file bytes) into
    $SCRATCH/cptac/<cohort>/rna/<id>/<filename>
verifying md5 against the manifest and skipping any file already present with the right
md5 (so re-running resumes a partial download safely).

Small (~4 GB total across all 3 cohorts, per docs/cptac_access.md) -- plain urllib is
enough, no gdc-client binary needed, matching the style of gdc_rna_query.py /
gdc_clinical_query.py (metadata queries already use urllib against the same API).

Usage (team venv is fine -- this only needs the standard library; login node, has internet):
    source scripts/narval/env.sh
    python scripts/cptac/download_rna.py --cohort luad
    python scripts/cptac/download_rna.py --cohort all      # luad, ccrcc, ucec in sequence
"""
import argparse
import csv
import hashlib
import os
import urllib.request

API_DATA = "https://api.gdc.cancer.gov/data"
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
COHORTS = ["luad", "ccrcc", "ucec"]
CHUNK = 1 << 20  # 1 MB


def md5sum(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(CHUNK), b""):
            h.update(chunk)
    return h.hexdigest()


def download_one(file_id, out_path, expected_md5):
    req = urllib.request.Request(f"{API_DATA}/{file_id}")
    with urllib.request.urlopen(req, timeout=300) as r, open(out_path, "wb") as fh:
        while True:
            chunk = r.read(CHUNK)
            if not chunk:
                break
            fh.write(chunk)
    actual_md5 = md5sum(out_path)
    if actual_md5 != expected_md5:
        os.remove(out_path)
        raise ValueError(f"md5 mismatch: expected {expected_md5}, got {actual_md5}")


def run_cohort(cohort, scratch):
    manifest = os.path.join(REPO_ROOT, "manifests", "cptac", f"cptac_rna_{cohort}.txt")
    out_dir = os.path.join(scratch, "cptac", cohort, "rna")
    with open(manifest, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    n_ok = n_skipped = n_failed = 0
    for r in rows:
        file_dir = os.path.join(out_dir, r["id"])
        out_path = os.path.join(file_dir, r["filename"])
        if os.path.exists(out_path) and md5sum(out_path) == r["md5"]:
            n_skipped += 1
            continue
        os.makedirs(file_dir, exist_ok=True)
        try:
            download_one(r["id"], out_path, r["md5"])
            n_ok += 1
        except Exception as e:
            n_failed += 1
            print(f"  FAILED {cohort}/{r['id']}/{r['filename']}: {type(e).__name__}: {e}")

    print(f"{cohort}: {n_ok} downloaded, {n_skipped} already present (md5 ok), "
          f"{n_failed} failed, {len(rows)} total -> {out_dir}")
    return n_ok, n_skipped, n_failed


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", required=True, choices=COHORTS + ["all"])
    args = p.parse_args()

    scratch = os.environ.get("SCRATCH")
    if not scratch:
        raise SystemExit("$SCRATCH not set (source scripts/narval/env.sh first)")

    cohorts = COHORTS if args.cohort == "all" else [args.cohort]
    totals = [0, 0, 0]
    for cohort in cohorts:
        ok, skipped, failed = run_cohort(cohort, scratch)
        totals[0] += ok
        totals[1] += skipped
        totals[2] += failed

    if len(cohorts) > 1:
        print(f"\nall cohorts: {totals[0]} downloaded, {totals[1]} already present, "
              f"{totals[2]} failed")


if __name__ == "__main__":
    main()
