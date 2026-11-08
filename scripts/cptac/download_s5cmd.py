"""Fast CPTAC slide download: one slide per patient, parallel s5cmd straight from IDC's S3.

Why not download_slides.py: that script fetches one series at a time through idc-index
(~8.7 MB/s). Narval's outbound bandwidth to IDC is capped at roughly 8 MB/s for the whole
cluster (measured 2026-11-07: three login nodes in parallel gave 1 + 3 + 4 MB/s), so the
only real speed-up is downloading fewer bytes. The external test needs one slide per
patient, so we keep each patient's largest tumour series (most tissue):
469 GB -> 189 GB (LUAD 89, UCEC 50, CCRCC 51).

Writes the same layout as download_slides.py, so either script can resume the other:
    $SCRATCH/cptac/<cohort>/slides/<PatientID>/<SeriesInstanceUID>/*.dcm
and the chosen series to $SCRATCH/cptac/<cohort>/selected_series.csv.

Run in the idc venv on a login node (compute nodes have no internet):
    module load StdEnv/2023 python/3.11 arrow/18.1.0 scipy-stack
    source "$SCRATCH/venvs/idc/bin/activate"
    python scripts/cptac/download_s5cmd.py --cohort luad --dry_run
    python scripts/cptac/download_s5cmd.py --cohort luad

Re-running is safe: s5cmd -n -s skips files already present with the same size.
"""
import argparse
import os
import subprocess
import time

import pandas as pd

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def select_series(cohort, all_slides=False):
    """One series per patient (the largest tumour slide), or every tumour slide."""
    m = pd.read_csv(os.path.join(REPO_ROOT, "manifests", "cptac",
                                 f"cptac_slides_download_{cohort}.csv"))
    pick = m.sort_values(["PatientID", "series_size_MB", "SeriesInstanceUID"],
                         ascending=[True, False, True])
    if not all_slides:
        pick = pick.groupby("PatientID", as_index=False).head(1)
    from idc_index import IDCClient
    urls = IDCClient().index[["SeriesInstanceUID", "series_aws_url"]]
    pick = pick.merge(urls, on="SeriesInstanceUID", how="left")
    missing = pick.series_aws_url.isna().sum()
    if missing:
        raise SystemExit(f"{cohort}: {missing} selected series have no S3 URL in idc-index")
    return pick.reset_index(drop=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", required=True, choices=["luad", "ccrcc", "ucec"])
    p.add_argument("--out", default=None, help="default: $SCRATCH/cptac/<cohort>")
    p.add_argument("--numworkers", type=int, default=32)
    p.add_argument("--all_slides", action="store_true",
                   help="every tumour slide per patient (as TCGA), not just the largest")
    p.add_argument("--dry_run", action="store_true")
    args = p.parse_args()

    out = args.out or os.path.join(os.environ["SCRATCH"], "cptac", args.cohort)
    slides = os.path.join(out, "slides")
    os.makedirs(slides, exist_ok=True)

    pick = select_series(args.cohort, args.all_slides)
    pick.to_csv(os.path.join(out, "all_series.csv" if args.all_slides else "selected_series.csv"), index=False)
    gb = pick.series_size_MB.sum() / 1e3
    print(f"{args.cohort}: {pick.PatientID.nunique()} patients, {len(pick)} series, {gb:.1f} GB -> {slides}")
    if args.dry_run:
        return

    cmd_file = os.path.join(out, "s5cmd_commands_all.txt" if args.all_slides else "s5cmd_commands.txt")
    with open(cmd_file, "w") as f:
        for r in pick.itertuples():
            f.write(f"cp -n -s --concurrency 8 {r.series_aws_url} "
                    f"{slides}/{r.PatientID}/{r.SeriesInstanceUID}/\n")

    t0 = time.time()
    rc = subprocess.run(["s5cmd", "--no-sign-request", "--numworkers", str(args.numworkers),
                         "--retry-count", "10", "run", cmd_file]).returncode
    print(f"{args.cohort}: s5cmd exit {rc} after {(time.time() - t0) / 3600:.2f} h")

    # Completeness: every selected series folder within 2% of its manifest size.
    incomplete = []
    for r in pick.itertuples():
        d = os.path.join(slides, r.PatientID, r.SeriesInstanceUID)
        mb = sum(os.path.getsize(os.path.join(d, x)) for x in os.listdir(d)) / 1e6 \
            if os.path.isdir(d) else 0.0
        if mb < 0.98 * r.series_size_MB:
            incomplete.append(r.SeriesInstanceUID)
    print(f"{args.cohort}: {len(pick) - len(incomplete)}/{len(pick)} series complete")
    raise SystemExit(0 if rc == 0 and not incomplete else 1)


if __name__ == "__main__":
    main()
