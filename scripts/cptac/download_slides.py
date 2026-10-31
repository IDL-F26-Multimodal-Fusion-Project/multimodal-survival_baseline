"""CPTAC slide (DICOM SM series) download -- Phase 5 CPTAC download.

Downloads the slides listed in a manifests/cptac/cptac_slides_download_<cohort>.csv row
(PatientID, StudyInstanceUID, SeriesInstanceUID, series_size_MB, SeriesDescription --
see scripts/cptac/idc_slides_query.py and docs/cptac_access.md for how that manifest was
built) into <out>/<PatientID>/<SeriesInstanceUID>/, via idc-index's download_dicom_series
(which itself shells out to s5cmd over plain HTTPS -- confirmed working from a Narval
login node in the Phase 1 access check).

Run inside the throwaway idc-index venv (NOT the team venv -- see hard rules):
    module load StdEnv/2023 python/3.11 arrow/18.1.0 scipy-stack
    source "$SCRATCH/venvs/idc/bin/activate"
    python scripts/cptac/download_slides.py --cohort luad --dry_run
    python scripts/cptac/download_slides.py --cohort luad --limit 2      # smoke test
    python scripts/cptac/download_slides.py --cohort luad                # full cohort

NOTE: the module-load line above adds scipy-stack (missing from idc_slides_query.py's
docstring) -- idc-index imports pandas, which the --no-download idc venv only sees via
the scipy-stack module's site-packages, the same mechanism scripts/narval/env.sh uses
for the team venv.

Re-running resumes: a series whose output folder's total file size is already within
2% of its expected series_size_MB is treated as complete and skipped, without calling
idc-index again -- cheap, and avoids re-listing a series we already have (DICOM series
have no per-file manifest md5 in our slide manifest, unlike the RNA manifests, so a
size-match is the completeness check here).

One line is appended per series to $SCRATCH/cptac/logs/<cohort>_slides.tsv (never per
tile/instance -- scratch is near its file-count limit, see Artefacts Outputs/
scratch_cleanup_plan_2026-10-31.md): series_uid, status, n_files, MB, seconds.
status is one of: downloaded, skipped_complete, failed.
"""
import argparse
import csv
import os
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SIZE_TOLERANCE = 0.98  # fraction of series_size_MB a folder must already have to count as complete


def dir_size_mb(path):
    total = 0
    for root, _dirs, files in os.walk(path):
        for f in files:
            total += os.path.getsize(os.path.join(root, f))
    return total / 1e6


def count_files(path):
    n = 0
    for _root, _dirs, files in os.walk(path):
        n += len(files)
    return n


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", required=True, choices=["luad", "ccrcc", "ucec"])
    p.add_argument("--manifest", default=None,
                    help="default: manifests/cptac/cptac_slides_download_<cohort>.csv")
    p.add_argument("--out", default=None,
                    help="default: $SCRATCH/cptac/<cohort>/slides")
    p.add_argument("--dry_run", action="store_true", help="print the plan only, download nothing")
    p.add_argument("--limit", type=int, default=None, help="only process the first N series")
    args = p.parse_args()

    manifest = args.manifest or os.path.join(
        REPO_ROOT, "manifests", "cptac", f"cptac_slides_download_{args.cohort}.csv")
    scratch = os.environ.get("SCRATCH")
    if not scratch and not args.out:
        raise SystemExit("--out not given and $SCRATCH not set (source scripts/narval/env.sh first)")
    out_root = args.out or os.path.join(scratch, "cptac", args.cohort, "slides")
    log_dir = os.path.join(scratch, "cptac", "logs") if scratch else None

    with open(manifest, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if args.limit:
        rows = rows[: args.limit]

    print(f"{args.cohort}: {len(rows)} series from {manifest} -> {out_root}")
    if args.dry_run:
        total_mb = sum(float(r["series_size_MB"]) for r in rows)
        for r in rows:
            print(f"  would download {r['PatientID']}/{r['SeriesInstanceUID']} "
                  f"({float(r['series_size_MB']):.0f} MB)")
        print(f"dry run: {len(rows)} series, {total_mb / 1000:.2f} GB total -- nothing downloaded")
        return

    from idc_index import IDCClient
    client = IDCClient()

    os.makedirs(log_dir, exist_ok=True)
    log_path = os.path.join(log_dir, f"{args.cohort}_slides.tsv")
    is_new_log = not os.path.exists(log_path)
    log_fh = open(log_path, "a")
    if is_new_log:
        log_fh.write("series_uid\tstatus\tn_files\tMB\tseconds\n")

    n_downloaded = n_skipped = n_failed = 0
    for r in rows:
        patient_dir = os.path.join(out_root, r["PatientID"])
        series_dir = os.path.join(patient_dir, r["SeriesInstanceUID"])
        expected_mb = float(r["series_size_MB"])

        if os.path.isdir(series_dir) and dir_size_mb(series_dir) >= expected_mb * SIZE_TOLERANCE:
            n_files = count_files(series_dir)
            mb = dir_size_mb(series_dir)
            log_fh.write(f"{r['SeriesInstanceUID']}\tskipped_complete\t{n_files}\t{mb:.1f}\t0.0\n")
            log_fh.flush()
            n_skipped += 1
            continue

        os.makedirs(patient_dir, exist_ok=True)
        t0 = time.time()
        try:
            client.download_dicom_series(
                r["SeriesInstanceUID"], patient_dir,
                dirTemplate="%SeriesInstanceUID",
            )
            elapsed = time.time() - t0
            n_files = count_files(series_dir)
            mb = dir_size_mb(series_dir)
            status = "downloaded"
            n_downloaded += 1
        except Exception as e:
            elapsed = time.time() - t0
            n_files = count_files(series_dir) if os.path.isdir(series_dir) else 0
            mb = dir_size_mb(series_dir) if os.path.isdir(series_dir) else 0.0
            status = "failed"
            n_failed += 1
            print(f"  FAILED {r['PatientID']}/{r['SeriesInstanceUID']}: {type(e).__name__}: {e}")

        log_fh.write(f"{r['SeriesInstanceUID']}\t{status}\t{n_files}\t{mb:.1f}\t{elapsed:.1f}\n")
        log_fh.flush()

    log_fh.close()
    print(f"{args.cohort}: {n_downloaded} downloaded, {n_skipped} already complete, "
          f"{n_failed} failed -> {log_path}")


if __name__ == "__main__":
    main()
