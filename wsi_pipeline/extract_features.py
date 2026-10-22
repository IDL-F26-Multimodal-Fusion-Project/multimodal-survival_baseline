"""
Tissue segmentation -> 256x256 patches at 20x -> CTransPath and/or UNI features, in one pass.

Matches the SurvPath paper's preprocessing: Otsu tissue mask on a thumbnail, non-overlapping
256x256 patches at 20x (~0.5 um/px; 40x slides are read at 512 px and downsampled), each patch
resized to 224 for the encoder. Patches are read once and fed to every requested encoder.

Output (names match datasets_csv/metadata slide_id, so the repo can load them directly):
    <out_dir>/<encoder>/pt_files/<slide_id without .svs>.pt   float32 [N, D]
    <out_dir>/coords/<slide_id without .svs>.npy              int    [N, 2] level-0 x,y
Slides already done for every encoder are skipped, so jobs can be resubmitted safely.

Usage (one SLURM array task = one chunk of the slide list):
    python extract_features.py --slide_dir $SCRATCH/tcga_wsi --out_dir $SCRATCH/idl_shared/features \
        --repo_dir ~/multimodal-survival_baseline --encoders ctranspath uni \
        --num_chunks 40 --chunk_id $SLURM_ARRAY_TASK_ID
"""
import argparse
import glob
import os
import time

import cv2
import numpy as np
import openslide
import pandas as pd
import torch
from torch.utils.data import DataLoader, Dataset

from encoders import DIMS, IMAGENET_MEAN, IMAGENET_STD, build_encoder

TARGET_MAG = 20
PATCH = 256
ENC_SIZE = 224


# ----------------------------------------------------------------------------- slide utils
def base_magnification(slide):
    mag = slide.properties.get("aperio.AppMag") or slide.properties.get(openslide.PROPERTY_NAME_OBJECTIVE_POWER)
    if mag:
        return float(mag)
    mpp = slide.properties.get(openslide.PROPERTY_NAME_MPP_X)
    if mpp:
        return 40.0 if float(mpp) < 0.375 else 20.0
    return 40.0  # TCGA default when metadata is missing


def tissue_coords(slide, patch_lvl0, min_tissue=0.5, thumb_ds=32):
    """Otsu on the HSV saturation channel of a thumbnail (CLAM-style); keep grid cells with >= min_tissue."""
    W, H = slide.dimensions
    thumb = np.array(slide.get_thumbnail((max(1, W // thumb_ds), max(1, H // thumb_ds))).convert("RGB"))
    sx, sy = W / thumb.shape[1], H / thumb.shape[0]
    sat = cv2.cvtColor(thumb, cv2.COLOR_RGB2HSV)[:, :, 1]
    sat = cv2.medianBlur(sat, 7)
    _, mask = cv2.threshold(sat, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, np.ones((4, 4), np.uint8)) > 0
    # integral image -> tissue fraction of every grid cell
    ii = np.pad(mask.astype(np.float32), ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    coords = []
    for y in range(0, H - patch_lvl0 + 1, patch_lvl0):
        y0, y1 = int(y / sy), max(int((y + patch_lvl0) / sy), int(y / sy) + 1)
        for x in range(0, W - patch_lvl0 + 1, patch_lvl0):
            x0, x1 = int(x / sx), max(int((x + patch_lvl0) / sx), int(x / sx) + 1)
            area = (y1 - y0) * (x1 - x0)
            frac = (ii[y1, x1] - ii[y0, x1] - ii[y1, x0] + ii[y0, x0]) / area
            if frac >= min_tissue:
                coords.append((x, y))
    return np.array(coords, dtype=np.int64).reshape(-1, 2)


class PatchDataset(Dataset):
    def __init__(self, path, coords, patch_lvl0):
        self.path, self.coords, self.patch_lvl0 = path, coords, patch_lvl0
        self.slide = None
        mean = torch.tensor(IMAGENET_MEAN).view(3, 1, 1)
        std = torch.tensor(IMAGENET_STD).view(3, 1, 1)
        self.mean, self.std = mean, std

    def __len__(self):
        return len(self.coords)

    def __getitem__(self, i):
        if self.slide is None:  # one handle per worker
            self.slide = openslide.OpenSlide(self.path)
            ds = self.patch_lvl0 / PATCH
            self.level = self.slide.get_best_level_for_downsample(ds + 1e-3)
            self.read_px = int(round(self.patch_lvl0 / self.slide.level_downsamples[self.level]))
        x, y = self.coords[i]
        img = self.slide.read_region((int(x), int(y)), self.level, (self.read_px, self.read_px)).convert("RGB")
        img = np.asarray(img)
        if img.shape[0] != PATCH:
            img = cv2.resize(img, (PATCH, PATCH), interpolation=cv2.INTER_AREA)  # the 256 px @ 20x patch
        img = cv2.resize(img, (ENC_SIZE, ENC_SIZE), interpolation=cv2.INTER_CUBIC)  # encoder input
        t = torch.from_numpy(img).permute(2, 0, 1).float().div_(255)
        return (t - self.mean) / self.std


# ----------------------------------------------------------------------------- main
def slide_name_map(repo_dir):
    """GDC file names can differ in case from the repo's slide_id; map lower-case -> repo name."""
    m = {}
    for f in glob.glob(os.path.join(repo_dir, "datasets_csv/metadata/tcga_*.csv")):
        for s in pd.read_csv(f, usecols=["slide_id"]).slide_id.unique():
            m[s.lower()] = s
    return m


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--slide_dir", required=True, help="searched recursively for *.svs (gdc-client makes one folder per file)")
    p.add_argument("--out_dir", required=True)
    p.add_argument("--repo_dir", required=True)
    p.add_argument("--encoders", nargs="+", default=["ctranspath", "uni"], choices=list(DIMS))
    p.add_argument("--num_chunks", type=int, default=1)
    p.add_argument("--chunk_id", type=int, default=0)
    p.add_argument("--batch_size", type=int, default=256)
    p.add_argument("--num_workers", type=int, default=8)
    p.add_argument("--min_tissue", type=float, default=0.5)
    p.add_argument("--no_pretrained", action="store_true", help="random weights (pipeline testing only)")
    args = p.parse_args()

    names = slide_name_map(args.repo_dir)
    slides = sorted(f for f in glob.glob(os.path.join(args.slide_dir, "**", "*.svs"), recursive=True)
                    if os.path.basename(f).lower() in names)
    mine = slides[args.chunk_id::args.num_chunks]
    print(f"{len(slides)} slides matched to repo metadata; chunk {args.chunk_id}/{args.num_chunks}: {len(mine)}", flush=True)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    use_amp = device.type == "cuda"
    models = {e: build_encoder(e, pretrained=not args.no_pretrained).to(device) for e in args.encoders}
    for e in args.encoders:
        os.makedirs(os.path.join(args.out_dir, e, "pt_files"), exist_ok=True)
    os.makedirs(os.path.join(args.out_dir, "coords"), exist_ok=True)

    for k, path in enumerate(mine):
        stem = names[os.path.basename(path).lower()][: -len(".svs")]
        outs = {e: os.path.join(args.out_dir, e, "pt_files", stem + ".pt") for e in args.encoders}
        todo = [e for e in args.encoders if not os.path.exists(outs[e])]
        if not todo:
            continue
        t0 = time.time()
        try:
            slide = openslide.OpenSlide(path)
            patch_lvl0 = int(round(PATCH * base_magnification(slide) / TARGET_MAG))
            coords = tissue_coords(slide, patch_lvl0, args.min_tissue)
            slide.close()
            if len(coords) == 0:
                print(f"[{k+1}/{len(mine)}] {stem}: no tissue found, skipped", flush=True)
                continue
            loader = DataLoader(PatchDataset(path, coords, patch_lvl0), batch_size=args.batch_size,
                                num_workers=args.num_workers, pin_memory=use_amp)
            feats = {e: [] for e in todo}
            with torch.inference_mode(), torch.autocast(device.type, dtype=torch.float16, enabled=use_amp):
                for x in loader:
                    x = x.to(device, non_blocking=True)
                    for e in todo:
                        feats[e].append(models[e](x).float().cpu())
            for e in todo:
                f = torch.cat(feats[e])
                assert f.shape == (len(coords), DIMS[e])
                torch.save(f, outs[e] + ".tmp")
                os.replace(outs[e] + ".tmp", outs[e])  # atomic: no half-written files after a timeout
            np.save(os.path.join(args.out_dir, "coords", stem + ".npy"), coords)
            print(f"[{k+1}/{len(mine)}] {stem}: {len(coords)} patches ({base_magnification(openslide.OpenSlide(path)):.0f}x base) "
                  f"{time.time()-t0:.0f}s", flush=True)
        except Exception as ex:  # keep going; failed slides are retried on resubmission
            print(f"[{k+1}/{len(mine)}] {stem}: FAILED {type(ex).__name__}: {ex}", flush=True)


if __name__ == "__main__":
    main()
