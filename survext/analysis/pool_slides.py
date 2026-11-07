"""Mean-pool each slide's tile features into one vector (one row per slide).

Used by S6 (can the slide predict the hospital?), E3 (contrastive pretraining on pooled
slide embeddings) and the TCGA-vs-CPTAC comparison. Output (not committed):
    $RESULTS_ROOT/pooled/<encoder>_<cohort>.csv.gz   columns: case_id, slide_id, site, n_tiles, f0..f{d-1}

    python -m survext.analysis.pool_slides --cohorts luad kirc ucec --encoder uni
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
import torch

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.data.cohort import load_cohort  # noqa: E402


def pool_cohort(cohort: str, features_dir: str) -> pd.DataFrame:
    coh = load_cohort(cohort, REPO)
    rows, vecs = [], []
    for cid, slides in coh.slides.items():
        for s in slides:
            f = torch.load(os.path.join(features_dir, f"{s}.pt"), map_location="cpu").float()
            vecs.append(f.mean(dim=0).numpy())
            rows.append({"case_id": cid, "slide_id": s, "site": coh.patients.loc[cid, "site"], "n_tiles": f.shape[0]})
    feats = pd.DataFrame(np.stack(vecs), columns=[f"f{i}" for i in range(vecs[0].shape[0])])
    return pd.concat([pd.DataFrame(rows), feats], axis=1)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohorts", nargs="+", default=["luad", "kirc", "ucec"])
    ap.add_argument("--encoder", default="uni")
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    a = ap.parse_args(argv)
    feats_dir = os.path.join(os.environ["FEATURES_ROOT"], a.encoder, "pt_files")
    out_dir = os.path.join(a.results_root, "pooled")
    os.makedirs(out_dir, exist_ok=True)
    for c in a.cohorts:
        df = pool_cohort(c, feats_dir)
        path = os.path.join(out_dir, f"{a.encoder}_{c}.csv.gz")
        df.to_csv(path, index=False)
        print(f"{c}: {len(df)} slides, {df.case_id.nunique()} patients -> {path}", flush=True)


if __name__ == "__main__":
    main()
