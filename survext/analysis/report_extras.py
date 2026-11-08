"""Report extras: parameter counts / output shapes, and training vs validation curves.

    python -m survext.analysis.report_extras --out baseline_results/final

model_sizes.csv: trainable parameters and the shape of each model's main tensors for LUAD inputs
  (50 Hallmark pathways over 4,241 genes; 1,024-d UNI or 768-d CTransPath tile features).
training_curves.png / training_curves.csv: mean training loss per epoch over the 15 LUAD runs for
  B3, B4, R0, F, D1 (ResNet-50), Fc (CTransPath); and the mean inner-validation c-index per epoch of
  D_IV (the only runs scored on held-out hospitals at every epoch).
"""
from __future__ import annotations

import argparse
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.data.cohort import load_cohort  # noqa: E402
from survext.models.factory import build_model  # noqa: E402


def sizes(out):
    os.chdir(REPO)
    coh = load_cohort("luad", REPO)
    comp = os.path.join(REPO, "datasets_csv/pathway_compositions/hallmarks_comps.csv")
    rows = []
    for label, name, dim, kw in [("B3 SNN", "snn", 1024, {}), ("B4 ABMIL (UNI)", "abmil", 1024, {}),
                                 ("R0 SurvPath (UNI)", "survpath", 1024, {}),
                                 ("F SurvPath + clinical late fusion (UNI)", "survpath_ext", 1024, {"clin_mode": "late"}),
                                 ("Fc F on CTransPath", "survpath_ext", 768, {"clin_mode": "late"}),
                                 ("E2 SurvPath + modality dropout", "survpath_ext", 1024, {"mod_drop_p": 0.2})]:
        m = build_model(name, coh.omic_sizes, coh.rna.shape[1], 4, dim, composition_file=comp, **kw)
        n = sum(p.numel() for p in m.parameters() if p.requires_grad)
        rows.append({"model": label, "trainable_parameters": n, "tile_feature_dim": dim,
                     "inputs": "N tiles x %d; 50 pathways (%d genes)" % (dim, coh.rna.shape[1]) if name != "snn"
                     else "%d genes" % coh.rna.shape[1],
                     "token_width": 256 if "survpath" in name else "", "output": "4 discrete hazards -> risk"})
    pd.DataFrame(rows).to_csv(os.path.join(out, "model_sizes.csv"), index=False)
    print(pd.DataFrame(rows)[["model", "trainable_parameters"]].to_string(index=False))


def curves(results_root, out):
    R = os.path.join(results_root, "survext")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.4))
    rows = []
    for cfg, label in [("B3", "B3 SNN (RNA)"), ("B4", "B4 ABMIL (UNI)"), ("R0", "R0 SurvPath (UNI)"),
                       ("F", "F (UNI)"), ("D1", "SurvPath (ResNet-50)"), ("Fc", "F (CTransPath)")]:
        logs = [pd.read_csv(f).train_loss.values for f in glob.glob(f"{R}/{cfg}/luad/seed*/fold*/train_log.csv")]
        if not logs:
            continue
        m = np.mean(np.stack(logs), axis=0)
        a1.plot(range(len(m)), m, label=f"{label} (n={len(logs)})")
        rows += [{"config_id": cfg, "epoch": e, "mean_train_loss": v, "runs": len(logs)} for e, v in enumerate(m)]
    a1.set(xlabel="epoch", ylabel="training loss (mean over runs)", title="Training (LUAD)", yscale="log")
    a1.legend(frameon=False, fontsize=7)
    vl = [pd.read_csv(f).val_cindex.values for f in glob.glob(f"{R}/D_IV/luad/seed*/fold*/train_log.csv")]
    vm = np.nanmean(np.stack(vl), axis=0)
    a2.plot(range(len(vm)), vm, color="#d62728", label=f"D_IV inner validation (n={len(vl)})")
    a2.axhline(0.5, color="#bbbbbb", lw=0.8, ls="--")
    a2.set(xlabel="epoch", ylabel="c-index on held-out hospitals", title="Validation (LUAD, SurvPath)")
    a2.legend(frameon=False, fontsize=7)
    rows += [{"config_id": "D_IV_val", "epoch": e, "mean_val_cindex": v, "runs": len(vl)} for e, v in enumerate(vm)]
    fig.tight_layout()
    fig.savefig(os.path.join(out, "figures", "training_curves.png"), dpi=150)
    pd.DataFrame(rows).to_csv(os.path.join(out, "training_curves.csv"), index=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    out = os.path.abspath(a.out)
    os.makedirs(os.path.join(out, "figures"), exist_ok=True)
    curves(a.results_root, out)
    sizes(out)


if __name__ == "__main__":
    main()
