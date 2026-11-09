"""Write $SCRATCH/cptac/<cohort>/slide_list.csv for embed_slides.py --slide-list.

One row per downloaded tumour series: path = the largest .dcm instance in the series
folder (OpenSlide's DICOM driver opens the whole series from it, as in read_test_slide.py),
slide_id = SeriesInstanceUID (the feature file name), case_id = CPTAC PatientID.

    python scripts/cptac/make_slide_list.py --cohort luad
"""
import argparse
import csv
import glob
import os

p = argparse.ArgumentParser()
p.add_argument("--cohort", required=True, choices=["luad", "ccrcc", "ucec"])
a = p.parse_args()
root = os.path.join(os.environ["SCRATCH"], "cptac", a.cohort)
rows, missing = [], 0
for series_dir in sorted(glob.glob(os.path.join(root, "slides", "*", "*"))):
    dcm = glob.glob(os.path.join(series_dir, "*.dcm"))
    if not dcm:
        missing += 1
        continue
    rows.append({"path": max(dcm, key=os.path.getsize), "slide_id": os.path.basename(series_dir),
                 "case_id": os.path.basename(os.path.dirname(series_dir))})
out = os.path.join(root, "slide_list.csv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["path", "slide_id", "case_id"])
    w.writeheader()
    w.writerows(rows)
print(f"{a.cohort}: {len(rows)} series, {len({r['case_id'] for r in rows})} patients, {missing} empty -> {out}")
