"""Exploratory (c): compact prototype summaries of each slide (a simplified MMP/PANTHER).

    python -m survext.analysis.prototypes --cohort luad --encoder uni --k 16

For each hospital-held-out fold, a k-means codebook (k prototypes) is fit on tiles sampled from
that fold's TRAINING slides only (up to 64 tiles per slide, fixed seed), so no test hospital
influences it. Every slide of the cohort (training and test) is then summarised as k tokens: the
mean of its tiles assigned to each prototype (the prototype centre itself when no tile is
assigned). Output, one file per slide and fold:
    $SCRATCH/indl_project/features/proto{k}_{encoder}/fold{f}/pt_files/<slide>.pt   [k, dim]
Training then reads them with `--features_dir .../fold{fold}/pt_files` (the fold is filled in).
With --all (CPTAC external test): one codebook from all TCGA cohort slides; TCGA slides go to
.../foldall/pt_files (read by the all-TCGA fit, fold -1) and the matching CPTAC cohort's slides to
$SCRATCH/indl_project/cptac_features/proto{k}_{encoder}/pt_files.
Simplification vs MMP: hard k-means assignment instead of a Gaussian mixture, and no mixture
weights appended to the tokens.
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import torch
from sklearn.cluster import KMeans

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.data.cohort import load_cohort, load_split  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cohort", required=True, choices=["luad", "kirc", "ucec"])
    ap.add_argument("--encoder", default="uni")
    ap.add_argument("--features_dir", default=None, help="default: $FEATURES_ROOT/<encoder>/pt_files")
    ap.add_argument("--k", type=int, default=16)
    ap.add_argument("--per_slide", type=int, default=64)
    ap.add_argument("--all", action="store_true", help="one codebook from all TCGA slides; also encode CPTAC")
    a = ap.parse_args(argv)
    os.chdir(REPO)
    feats = a.features_dir or os.path.join(os.environ["FEATURES_ROOT"], a.encoder, "pt_files")
    out_root = os.path.join(os.environ["SCRATCH"], "indl_project", "features", f"proto{a.k}_{a.encoder}")
    coh = load_cohort(a.cohort, REPO)
    slides_of = coh.slides
    all_slides = sorted({s for v in slides_of.values() for s in v})
    rng = np.random.default_rng(0)

    # 1) one tile sample per slide (reused by every fold's codebook)
    sample = {}
    for s in all_slides:
        x = torch.load(os.path.join(feats, f"{s}.pt"), map_location="cpu").float()
        idx = rng.choice(x.shape[0], min(a.per_slide, x.shape[0]), replace=False)
        sample[s] = x[idx].numpy()
    if a.all:
        return encode_all(a, feats, out_root, all_slides, sample)
    # 2) per-fold codebooks from training slides only
    centres = []
    for f in range(5):
        tr, _ = load_split(f"splits/5foldcv/tcga_{a.cohort}", f, REPO)
        tr_slides = [s for c in tr if c in slides_of for s in slides_of[c]]
        X = np.concatenate([sample[s] for s in tr_slides])
        km = KMeans(n_clusters=a.k, n_init=4, random_state=0).fit(X)
        centres.append(torch.tensor(km.cluster_centers_, dtype=torch.float32))
        print(f"{a.cohort} fold {f}: codebook from {len(tr_slides)} training slides, {len(X)} tiles", flush=True)
    C = torch.stack(centres)  # [5, k, dim]
    for f in range(5):
        os.makedirs(os.path.join(out_root, f"fold{f}", "pt_files"), exist_ok=True)
    # 3) every slide summarised under every fold's codebook (one read per slide)
    dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    Cd = C.to(dev)
    for n, s in enumerate(all_slides, 1):
        x = torch.load(os.path.join(feats, f"{s}.pt"), map_location="cpu").float().to(dev)
        for f in range(5):
            assign = torch.cdist(x, Cd[f]).argmin(dim=1)
            tok = Cd[f].clone()
            counts = torch.bincount(assign, minlength=a.k)
            sums = torch.zeros_like(tok).index_add_(0, assign, x)
            has = counts > 0
            tok[has] = sums[has] / counts[has, None]
            torch.save(tok.cpu(), os.path.join(out_root, f"fold{f}", "pt_files", f"{s}.pt"))
        if n % 100 == 0:
            print(f"{n}/{len(all_slides)} slides", flush=True)
    print(f"done: {len(all_slides)} slides x 5 folds -> {out_root}", flush=True)


def summarise(x, C, k):
    assign = torch.cdist(x, C).argmin(dim=1)
    tok = C.clone()
    counts = torch.bincount(assign, minlength=k)
    sums = torch.zeros_like(tok).index_add_(0, assign, x)
    has = counts > 0
    tok[has] = sums[has] / counts[has, None]
    return tok


def encode_all(a, feats, out_root, all_slides, sample):
    import csv
    X = np.concatenate([sample[s] for s in all_slides])
    C = torch.tensor(KMeans(n_clusters=a.k, n_init=4, random_state=0).fit(X).cluster_centers_, dtype=torch.float32)
    print(f"{a.cohort}: all-TCGA codebook from {len(all_slides)} slides, {len(X)} tiles", flush=True)
    od = os.path.join(out_root, "foldall", "pt_files")
    os.makedirs(od, exist_ok=True)
    for s in all_slides:
        x = torch.load(os.path.join(feats, f"{s}.pt"), map_location="cpu").float()
        torch.save(summarise(x, C, a.k), os.path.join(od, f"{s}.pt"))
    cp = {"luad": "luad", "kirc": "ccrcc", "ucec": "ucec"}[a.cohort]
    sc = os.environ["SCRATCH"]
    cdir = os.path.join(sc, "indl_project", "cptac_features", a.encoder, "pt_files")
    cod = os.path.join(sc, "indl_project", "cptac_features", f"proto{a.k}_{a.encoder}", "pt_files")
    os.makedirs(cod, exist_ok=True)
    rows = list(csv.DictReader(open(os.path.join(sc, "cptac", cp, "slide_list.csv"))))
    for r in rows:
        x = torch.load(os.path.join(cdir, f"{r['slide_id']}.pt"), map_location="cpu").float()
        torch.save(summarise(x, C, a.k), os.path.join(cod, f"{r['slide_id']}.pt"))
    print(f"done: {len(all_slides)} TCGA slides -> {od}; {len(rows)} CPTAC-{cp} slides -> {cod}", flush=True)


if __name__ == "__main__":
    main()
