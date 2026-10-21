"""Phase 1 patient join, step A3: slide -> patient map, from filenames already on disk.

No GDC query needed here -- the TCGA barcode is embedded in the slide filename itself.
For every .svs under $SLIDES_ROOT/tcga_<cohort>/slides/:
    slide_id = filename (e.g. TCGA-05-4244-01Z-00-DX1.d4ff32cd-....svs)
    case_id  = first 12 characters of the barcode (TCGA-05-4244)
    site     = barcode characters 6-7 (05)
    sample_type_code = barcode characters 14-15 (01 = primary tumor, 11 = normal, etc.)

The written CSV deliberately has no local filesystem path column -- $SLIDES_ROOT
differs per person, so a path baked into a committed manifest would be both wrong for
a teammate and a personal-path leak. Downstream code re-derives it from slide_id via
common.local_slide_index() when it actually needs to open a file.

Usage (from repo root):
    source scripts/narval/env.sh
    python scripts/data_prep/02_slide_map.py luad kirc ucec
"""
import csv
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import MANIFEST_DIR  # noqa: E402

# TCGA barcode sample-type codes that count as a tumor sample for our purposes
# (01 = primary tumor; the others are listed for completeness/logging only).
SAMPLE_TYPE_NAMES = {
    "01": "Primary Tumor", "02": "Recurrent Tumor", "03": "Primary Blood Derived Cancer",
    "05": "Additional - New Primary", "06": "Metastatic", "07": "Additional Metastatic",
    "11": "Solid Tissue Normal",
}


def main(cohorts):
    slides_root = os.environ.get("SLIDES_ROOT")
    if not slides_root:
        raise SystemExit("SLIDES_ROOT not set -- source scripts/narval/env.sh first")

    for cohort in cohorts:
        svs_paths = sorted(glob.glob(os.path.join(slides_root, f"tcga_{cohort}", "slides", "*", "*.svs")))
        rows = []
        for path in svs_paths:
            filename = os.path.basename(path)
            barcode = filename.split(".")[0]  # e.g. TCGA-05-4244-01Z-00-DX1
            parts = barcode.split("-")
            if len(parts) < 4:
                print(f"  WARNING: unexpected filename, can't parse barcode: {filename}")
                continue
            case_id = "-".join(parts[:3])
            site = parts[1]
            sample_type_code = parts[3][:2]
            rows.append({
                "slide_id": filename,
                "case_id": case_id,
                "site": site,
                "sample_type_code": sample_type_code,
                "sample_type_name": SAMPLE_TYPE_NAMES.get(sample_type_code, "Unknown"),
            })

        out_path = os.path.join(MANIFEST_DIR, f"slide_map_{cohort}.csv")
        with open(out_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        patients = sorted({r["case_id"] for r in rows})
        dx_count = sum(1 for r in rows if r["sample_type_code"] == "01")
        print(f"{cohort}: {len(rows)} slides, {len(patients)} patients, {dx_count} primary-tumor slides "
              f"-> {out_path}")


if __name__ == "__main__":
    main(sys.argv[1:] or ["luad", "kirc", "ucec"])
