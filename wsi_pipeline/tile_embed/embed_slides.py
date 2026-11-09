"""Find tissue on each slide, cut 256x256 tiles at 20x, embed every tile, save one .pt file per slide."""
import argparse                                   # reads options typed on the command line
import os                                         # file operations (rename, paths)
from concurrent.futures import ThreadPoolExecutor # reads several tiles from disk at once
from pathlib import Path                          # easy file paths

import cv2                                        # image processing (colour conversion, thresholding)
import numpy as np                                # arrays of numbers
import openslide                                  # opens .svs slide files
import torch                                      # deep-learning library
import torch.nn as nn                             # building blocks for the encoder
import torchvision                                # contains ResNet-50
from PIL import Image                             # image objects

TILE = 256                                        # tile size in pixels
TARGET_MPP = 0.5                                  # 0.5 microns per pixel = 20x magnification
MIN_TISSUE = 0.5                                  # keep a tile only if at least half of it is tissue


def get_mpp(slide):
    """Return the size of one pixel of the slide in microns."""
    mpp = slide.properties.get("openslide.mpp-x")                  # pixel size stored in the file
    if mpp:                                                        # if the file has it
        return float(mpp)                                          # use it
    mag = slide.properties.get("aperio.AppMag")                    # otherwise use the scan magnification
    if mag:                                                        # e.g. 20 or 40
        return 10.0 / float(mag)                                   # 20x -> 0.5, 40x -> 0.25
    raise ValueError("pixel size unknown")                         # cannot tile without it


def find_tissue(slide):
    """Return a small tissue mask (1 = tissue) and how many slide pixels one mask pixel covers."""
    thumb = slide.get_thumbnail((2048, 2048)).convert("RGB")       # small picture of the whole slide
    rgb = np.array(thumb)                                          # as an array of numbers
    sat = cv2.cvtColor(rgb, cv2.COLOR_RGB2HSV)[:, :, 1]            # colour saturation: glass is grey, tissue is coloured
    sat = cv2.medianBlur(sat, 7)                                   # smooth out noise
    cut, _ = cv2.threshold(sat, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)  # pick the cut-off automatically
    mask = (sat > max(cut, 8)).astype(np.uint8)                    # 1 where saturation is above the cut-off
    mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, np.ones((5, 5), np.uint8))  # fill small holes
    mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, np.ones((3, 3), np.uint8))   # remove tiny specks
    w0, h0 = slide.dimensions                                      # full slide size in pixels
    return mask, w0 / mask.shape[1], h0 / mask.shape[0], rgb       # mask, scale x, scale y, thumbnail


def tile_positions(slide, mask, sx, sy, mpp):
    """List the top-left corner (level-0 pixels) of every tile that is mostly tissue."""
    step = TILE * TARGET_MPP / mpp                                 # tile width in level-0 pixels (512 for a 40x scan)
    w0, h0 = slide.dimensions                                      # full slide size
    nx, ny = int(w0 // step), int(h0 // step)                      # number of whole tiles across and down
    cw, ch = int(round(nx * step / sx)), int(round(ny * step / sy))  # part of the mask covered by the grid
    frac = cv2.resize(mask[:ch, :cw].astype(np.float32), (nx, ny), interpolation=cv2.INTER_AREA)  # tissue share per tile
    iy, ix = np.nonzero(frac >= MIN_TISSUE)                        # grid cells that are mostly tissue
    coords = np.stack([ix * step, iy * step], axis=1).astype(np.int64)  # their corners in level-0 pixels
    return coords, step


def read_tile(slide, x, y, step, mpp):
    """Read one tile as a 256x256 RGB array at 20x."""
    ds = TARGET_MPP / mpp                                          # level-0 pixels per output pixel
    level = slide.get_best_level_for_downsample(ds)                # best stored zoom level that is not too blurry
    size = int(round(TILE * ds / slide.level_downsamples[level]))  # pixels to read at that level
    img = slide.read_region((int(x), int(y)), level, (size, size)) # read the region
    bg = Image.new("RGB", img.size, (255, 255, 255))               # white background
    bg.paste(img, mask=img.split()[3])                             # paste so transparent pixels become white
    if bg.size != (TILE, TILE):                                    # if the zoom level did not match exactly
        bg = bg.resize((TILE, TILE), Image.LANCZOS)                # resize to 256x256
    return np.array(bg)                                            # as an array


def load_encoder(name, weights, device):
    """Return (model, number of values per tile). 'resnet50' gives 1024, 'uni' gives 1024, 'ctranspath' gives 768."""
    if name == "resnet50":
        m = torchvision.models.resnet50(weights=None)              # empty ResNet-50
        if weights:                                                # weights file given (needed on Narval, no internet)
            m.load_state_dict(torch.load(weights, map_location="cpu"))
        else:                                                      # otherwise download (laptop / Colab only)
            m = torchvision.models.resnet50(weights=torchvision.models.ResNet50_Weights.IMAGENET1K_V1)
        model = nn.Sequential(m.conv1, m.bn1, m.relu, m.maxpool, m.layer1, m.layer2, m.layer3,
                              nn.AdaptiveAvgPool2d(1), nn.Flatten())  # stop at layer3 -> 1024 numbers per tile
        dim = 1024                                                 # size of the output
    elif name == "uni":
        import timm                                                # model library
        # reads UNI from the Hugging Face cache; set HF_HUB_OFFLINE=1 and HF_HOME on Narval
        model = timm.create_model("hf-hub:MahmoodLab/uni", pretrained=True, init_values=1e-5, dynamic_img_size=True)
        dim = 1024                                                 # size of the output
    elif name == "ctranspath":
        import sys                                                 # to make the repo root importable
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # repo root, so wsi_pipeline/ is found
        from wsi_pipeline.encoders import build_encoder            # shared CTransPath loader (Swin-T + conv stem)
        # reads CTransPath from the Hugging Face cache; set HF_HUB_OFFLINE=1 and HF_HOME on Narval
        model = build_encoder("ctranspath")                        # ImageNet mean/std at 224, same as embed() below
        dim = 768                                                  # size of the output
    else:
        raise ValueError("encoder must be resnet50, uni or ctranspath")  # anything else is a typo
    return model.eval().to(device), dim                            # evaluation mode, on the GPU if there is one


@torch.inference_mode()                                            # no gradients needed: faster, less memory
def embed(model, tiles, device):
    """tiles: uint8 array [B,256,256,3] -> float tensor [B,dim]."""
    x = torch.from_numpy(tiles).to(device).permute(0, 3, 1, 2).float() / 255.0  # to [B,3,256,256], values 0..1
    x = torch.nn.functional.interpolate(x, size=(224, 224), mode="bilinear", antialias=True)  # models expect 224
    mean = torch.tensor([0.485, 0.456, 0.406], device=device).view(1, 3, 1, 1)  # standard ImageNet colour mean
    std = torch.tensor([0.229, 0.224, 0.225], device=device).view(1, 3, 1, 1)   # standard ImageNet colour spread
    return model((x - mean) / std).float().cpu()                   # normalise, embed, return on CPU


def process(path, model, device, out_dir, batch, max_tiles, threads, name=None, stain_norm="none"):
    """Handle one slide. Returns a short status string."""
    slide = openslide.OpenSlide(str(path))                         # open the slide
    mpp = get_mpp(slide)                                           # pixel size
    if mpp > TARGET_MPP / 0.87:                                    # scan is blurrier than 20x
        return "skipped: scan coarser than 20x"                    # do not upsample
    mask, sx, sy, thumb = find_tissue(slide)                       # where is the tissue
    coords, step = tile_positions(slide, mask, sx, sy, mpp)        # which tiles to use
    if len(coords) == 0:                                           # blank slide
        return "skipped: no tissue found"
    if max_tiles and len(coords) > max_tiles:                      # optional cap for quick tests
        keep = np.sort(np.random.default_rng(0).choice(len(coords), max_tiles, replace=False))  # random, repeatable
        coords = coords[keep]                                      # keep only those tiles
    qc = thumb.copy()                                              # quality-check picture
    cnts, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)  # outline of tissue
    cv2.drawContours(qc, cnts, -1, (0, 200, 0), 2)                 # green outline
    for x, y in coords[:: max(1, len(coords) // 2000)]:            # blue box for (up to ~2000) kept tiles
        cv2.rectangle(qc, (int(x / sx), int(y / sy)), (int((x + step) / sx), int((y + step) / sy)), (0, 0, 255), 1)
    (out_dir / "qc").mkdir(parents=True, exist_ok=True)            # folder for the pictures
    Image.fromarray(qc).save(out_dir / "qc" / f"{name or path.stem}.jpg")  # save the picture
    note = ""
    read = lambda c: read_tile(slide, c[0], c[1], step, mpp)      # noqa: E731 - plain tile reader
    if stain_norm == "macenko":                                    # A4: one Macenko fit per slide
        from stain import apply as stain_apply, fit as stain_fit
        pick = coords[np.sort(np.random.default_rng(0).choice(len(coords), min(64, len(coords)), replace=False))]
        sample = [read(c) for c in pick]
        try:
            he, maxc = stain_fit(sample)
            read = lambda c: stain_apply(read_tile(slide, c[0], c[1], step, mpp), he, maxc)  # noqa: E731
            strip = np.concatenate([np.concatenate([t, stain_apply(t, he, maxc)], axis=0) for t in sample[:4]], axis=1)
            Image.fromarray(strip).save(out_dir / "qc" / f"stain_{name or path.stem}.jpg")  # top: raw, bottom: normalised
        except ValueError as e:                                    # too little stain: keep the raw colours
            note = f", stain fit failed ({e}); unnormalised"
    elif stain_norm != "none":
        raise ValueError(f"stain_norm {stain_norm}")
    feats = []                                                     # embeddings collected here
    with ThreadPoolExecutor(threads) as pool:                      # several reader threads
        for i in range(0, len(coords), batch):                     # go through tiles in batches
            chunk = coords[i:i + batch]                            # this batch's corners
            tiles = np.stack(list(pool.map(read, chunk)))          # read (and normalise) tiles
            feats.append(embed(model, tiles, device))              # embed the batch
    feats = torch.cat(feats)                                       # [N, dim] for the whole slide
    tmp = out_dir / f".{name or path.stem}.tmp"                            # write to a temp name first
    torch.save(feats, tmp)  # plain [N, dim] tensor, the format the team's pt_files folders use
    os.replace(tmp, out_dir / f"{name or path.stem}.pt")                   # rename: a half-written file is never mistaken for done
    return f"ok: {len(coords)} tiles{note}"                        # report success


def main():
    ap = argparse.ArgumentParser()                                 # command-line options
    ap.add_argument("--slides-dir", default=None)                  # folder with .svs files
    ap.add_argument("--slide-list", default=None)                  # or a CSV with columns path, slide_id (e.g. CPTAC DICOM entry files)
    ap.add_argument("--out-dir", required=True)                    # where to save features
    ap.add_argument("--encoder", default="resnet50")               # resnet50, uni or ctranspath
    ap.add_argument("--stain-norm", default="none", choices=["none", "macenko"])  # A4: per-slide Macenko before embedding
    ap.add_argument("--weights", default=None)                     # ResNet-50 weights file (optional)
    ap.add_argument("--batch", type=int, default=64)               # tiles per GPU batch
    ap.add_argument("--threads", type=int, default=4)              # tile-reading threads
    ap.add_argument("--max-tiles", type=int, default=None)         # cap per slide, for quick tests
    ap.add_argument("--limit", type=int, default=None) 
    ap.add_argument("--shard", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0))) # 
    ap.add_argument("--num-shards", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_COUNT", 1)))            # only the first N slides, for quick tests
    # ap.add_argument("--shard", type=int, default=0)                # for SLURM arrays: which part am I
    # ap.add_argument("--num-shards", type=int, default=1)           # for SLURM arrays: how many parts
    a = ap.parse_args()                                            # read them
    device = "cuda" if torch.cuda.is_available() else "cpu"        # GPU if available
    out_dir = Path(a.out_dir)                                      # output folder as a path
    out_dir.mkdir(parents=True, exist_ok=True)                     # create it
    if a.slide_list:                                               # explicit list: (path, output name)
        import csv
        with open(a.slide_list, newline="") as fh:
            slides = [(Path(r["path"]), r["slide_id"]) for r in csv.DictReader(fh)]
    else:
        exts = {".svs", ".tif", ".tiff", ".ndpi"}                  # slide file types
        slides = [(p, p.stem) for p in sorted(Path(a.slides_dir).rglob("*")) if p.suffix.lower() in exts]
    slides = slides[a.shard::a.num_shards]                         # this job's share
    if a.limit:                                                    # quick-test cap
        slides = slides[:a.limit]
    model, dim = load_encoder(a.encoder, a.weights, device)        # load the encoder once
    print(f"{len(slides)} slides, encoder={a.encoder}, dim={dim}, device={device}", flush=True)
    for n, (path, name) in enumerate(slides, 1):                   # one slide at a time
        if (out_dir / f"{name}.pt").exists():                      # already done in an earlier run
            print(f"[{n}/{len(slides)}] skip (done) {name}", flush=True)
            continue
        try:
            status = process(path, model, device, out_dir, a.batch, a.max_tiles, a.threads, name, a.stain_norm)  # do the work
        except Exception as e:                                     # one bad slide must not stop the job
            status = f"ERROR {type(e).__name__}: {e}"
        print(f"[{n}/{len(slides)}] {name} {status}", flush=True)  # progress line


if __name__ == "__main__":
    main()