"""Two report figures not covered by figures.py.

    python -m survext.analysis.figures_extra --tables <dir with main_table.csv> --out <dir>

1. data_efficiency.png: LUAD c-index vs share of labelled training patients (25 / 50 / 100%),
   without pretraining (E3.5a, E3.5b, R0) and with InfoNCE pretraining (E3.5c, E3.5d, E3.1);
   points = config means, bars = 95% fold-bootstrap CI (from main_table.csv).
2. embeddings_<cohort>.png: 2-D PCA of mean-pooled slide features, TCGA vs the matching CPTAC
   cohort, one panel per encoder (UNI, UNI after Macenko stain normalisation, CTransPath).
   The PCA is fit on TCGA only and CPTAC is projected into it. Also writes
   embeddings_summary.csv: per encoder and cohort, the distance between the TCGA and CPTAC
   centroids in TCGA standard-deviation units (mean over the first 10 PCA components) and the
   5-fold cross-validated accuracy of telling TCGA from CPTAC slides (logistic regression).
"""
from __future__ import annotations

import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.model_selection import cross_val_score  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

CPTAC_FOR = {"luad": "luad", "kirc": "ccrcc", "ucec": "ucec"}
TCGA_LIST = {"luad": "tcga_luad_available.csv", "kirc": "tcga_kirc.csv", "ucec": "tcga_ucec.csv"}


def data_efficiency(tables: str, out: str):
    t = pd.read_csv(os.path.join(tables, "main_table.csv"))
    t = t[t.cohort == "luad"].set_index("config_id")
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    for label, cfgs, col in (("no pretraining", ["E3.5a", "E3.5b", "R0"], "#555555"),
                             ("InfoNCE pretraining", ["E3.5c", "E3.5d", "E3.1"], "#1f77b4")):
        x = np.array([25, 50, 100])
        y = t.loc[cfgs, "cindex_mean"].values
        lo, hi = t.loc[cfgs, "ci_low"].values, t.loc[cfgs, "ci_high"].values
        ax.errorbar(x + (2 if "pre" in label else -2), y, yerr=[y - lo, hi - y], fmt="o-", color=col,
                    capsize=3, label=label)
    ax.axhline(0.5, color="#bbbbbb", lw=0.8, ls="--")
    ax.set(xlabel="labelled training patients (%)", ylabel="c-index (LUAD)", xticks=[25, 50, 100],
           title="Data efficiency, hospital-held-out CV")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "data_efficiency.png"), dpi=150)
    plt.close(fig)


def pooled(feat_dir: str, slide_ids: list) -> np.ndarray:
    rows = []
    for s in slide_ids:
        p = os.path.join(feat_dir, f"{s}.pt")
        if os.path.exists(p):
            rows.append(torch.load(p, map_location="cpu").float().mean(0).numpy())
    return np.stack(rows)


def embeddings(repo: str, out: str, encoders: dict):
    scratch = os.environ["SCRATCH"]
    summary = []
    for coh, cp in CPTAC_FOR.items():
        tcga_ids = [r["slide_id"].replace(".svs", "") for r in csv.DictReader(open(f"{repo}/datasets_csv/metadata/{TCGA_LIST[coh]}"))]
        cptac_ids = [r["slide_id"] for r in csv.DictReader(open(f"{scratch}/cptac/{cp}/slide_list.csv"))]
        fig, axes = plt.subplots(1, len(encoders), figsize=(4 * len(encoders), 3.8))
        for ax, (name, (tdir, cdir)) in zip(np.atleast_1d(axes), encoders.items()):
            a, b = pooled(tdir, tcga_ids), pooled(cdir, cptac_ids)
            pca = PCA(n_components=10, random_state=0).fit(a)
            za, zb = pca.transform(a), pca.transform(b)
            ax.scatter(za[:, 0], za[:, 1], s=5, alpha=0.5, label=f"TCGA-{coh.upper()} (n={len(a)})", color="#1f77b4")
            ax.scatter(zb[:, 0], zb[:, 1], s=5, alpha=0.5, label=f"CPTAC-{cp.upper()} (n={len(b)})", color="#d62728")
            ax.set(title=name, xlabel="PC1 (fit on TCGA)", ylabel="PC2")
            ax.legend(frameon=False, fontsize=7, markerscale=3)
            dist = float(np.mean(np.abs(zb.mean(0) - za.mean(0)) / za.std(0)))
            X = np.concatenate([a, b]); y = np.r_[np.zeros(len(a)), np.ones(len(b))]
            acc = float(cross_val_score(make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=3000)),
                                        X, y, cv=5, scoring="balanced_accuracy").mean())
            summary.append({"cohort": coh, "encoder": name, "n_tcga": len(a), "n_cptac": len(b),
                            "centroid_distance_tcga_sd": dist, "tcga_vs_cptac_balanced_accuracy": acc})
            print(summary[-1], flush=True)
        fig.tight_layout()
        fig.savefig(os.path.join(out, f"embeddings_{coh}.png"), dpi=150)
        plt.close(fig)
    pd.DataFrame(summary).to_csv(os.path.join(out, "embeddings_summary.csv"), index=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--repo", default=os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    data_efficiency(a.tables, a.out)
    s = os.environ["SCRATCH"] + "/indl_project"
    embeddings(a.repo, a.out, {
        "UNI": ("/scratch/sadeniji/idl_shared/features/uni/pt_files", f"{s}/cptac_features/uni/pt_files"),
        "UNI + Macenko": (f"{s}/features/uni_macenko/pt_files", f"{s}/cptac_features/uni_macenko/pt_files"),
        "CTransPath": (f"{s}/features/ctranspath/pt_files", f"{s}/cptac_features/ctranspath/pt_files"),
    })


if __name__ == "__main__":
    main()
