"""CPTAC slide readability test -- Phase 1 CPTAC access check.

Opens each downloaded CPTAC test slide (DICOM SM series, one directory per series) and
reports what's needed to decide how Phase 5 reads CPTAC: dimensions, pyramid levels,
microns-per-pixel, objective power, and whether a 256x256 region can be read at the
level closest to 20x (0.5 um/px) -- the same patch size/magnification wsi_pipeline uses
for TCGA (see wsi_pipeline/extract_features.py).

Tries openslide first (team env: `source scripts/narval/env.sh`, which loads the
openslide/4.0.0 module -- recent OpenSlide versions added a DICOM driver, so this may
just work). Falls back to wsidicom if openslide can't open the series: run this script
from inside the throwaway idc venv instead ($SCRATCH/venvs/idc), with
`pip install wsidicom` added there first (not the team venv).

Usage (from repo root):
    source scripts/narval/env.sh
    python scripts/cptac/read_test_slide.py --slide_dir "$SLIDES_ROOT/cptac_test"
"""
import argparse
import glob
import os

TARGET_MPP = 0.5  # ~20x


def dicom_entry_file(path):
    """OpenSlide's DICOM driver wants one instance file from the series, not the
    directory -- it then auto-discovers the sibling pyramid-level files by
    SeriesInstanceUID. The largest file is the base (highest-resolution) instance."""
    if os.path.isdir(path):
        dcm_files = glob.glob(os.path.join(path, "*.dcm"))
        if dcm_files:
            return max(dcm_files, key=os.path.getsize)
    return path


def try_openslide(path):
    import openslide
    slide = openslide.OpenSlide(dicom_entry_file(path))
    dims = slide.dimensions
    levels = slide.level_count
    mpp_x = slide.properties.get(openslide.PROPERTY_NAME_MPP_X)
    mag = slide.properties.get("aperio.AppMag") or slide.properties.get(openslide.PROPERTY_NAME_OBJECTIVE_POWER)
    # pick the level whose downsample puts us closest to TARGET_MPP
    base_mpp = float(mpp_x) if mpp_x else None
    level = 0
    if base_mpp:
        downsamples = slide.level_downsamples
        target_ds = TARGET_MPP / base_mpp
        level = min(range(len(downsamples)), key=lambda i: abs(downsamples[i] - target_ds))
    region = slide.read_region((0, 0), level, (256, 256)).convert("RGB")
    slide.close()
    return {
        "reader": "openslide", "dimensions": dims, "levels": levels,
        "mpp_x": base_mpp, "objective_power": mag,
        "region_level_read": level, "region_shape": region.size,
    }


def try_wsidicom(path):
    from wsidicom import WsiDicom
    slide = WsiDicom.open(path)
    dims = (slide.size.width, slide.size.height)
    levels = len(slide.levels)
    mpp = slide.base_level.pixel_spacing  # (row, col) mm/px typically; convert to um
    mpp_um = mpp.width * 1000 if mpp else None
    # closest level to target mpp
    level = min(
        range(levels),
        key=lambda i: abs((slide.levels[i].pixel_spacing.width * 1000 if slide.levels[i].pixel_spacing else 1e9) - TARGET_MPP),
    )
    region = slide.read_region((0, 0), level, (256, 256))
    slide.close()
    return {
        "reader": "wsidicom", "dimensions": dims, "levels": levels,
        "mpp_x": mpp_um, "objective_power": None,
        "region_level_read": level, "region_shape": region.size,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--slide_dir", required=True, help="folder containing one subfolder per downloaded series")
    args = p.parse_args()

    # a DICOM SM series is a directory of .dcm instance files (one per tile); openslide
    # and wsidicom both take the directory path, not a single file, for DICOM.
    entries = sorted(
        d for d in glob.glob(os.path.join(args.slide_dir, "*"))
        if os.path.isdir(d) or d.lower().endswith((".svs", ".dcm"))
    )
    if not entries:
        print(f"No slides found under {args.slide_dir}")
        return

    for path in entries:
        print(f"\n=== {path} ===")
        try:
            info = try_openslide(path)
        except Exception as e:
            print(f"  openslide failed: {type(e).__name__}: {e}")
            try:
                info = try_wsidicom(path)
            except Exception as e2:
                print(f"  wsidicom failed too: {type(e2).__name__}: {e2}")
                print("  -> neither reader could open this slide; see docs/cptac_access.md open questions")
                continue
        for k, v in info.items():
            print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
