"""
Reproduce the SurvPath (CVPR 2024) transcriptomics-only baselines on CPU.

Models (paper name -> repo --modality):
    MLP   -> omics
    SNN   -> snn
    S-MLP -> mlp_per_path

Put this file in the repo root (next to main.py) and run:
    python run_omics_baselines.py                  # all 3 models x 5 cohorts x 5 folds
    python run_omics_baselines.py --studies blca   # one cohort
    python run_omics_baselines.py --summarize_only # just rebuild the table

Hyperparameters follow the paper's supplement (RAdam, lr 5e-4, weight decay 1e-3,
batch size 1, DSS endpoint, 4 quartile bins, NLL survival loss). The paper does not
state the number of epochs; 20 is the code default (the released omics.sh uses 5).
"""
import argparse
import glob
import os
import subprocess
import sys

import pandas as pd

MODELS = {"MLP": "omics", "SNN": "snn", "S-MLP": "mlp_per_path"}
STUDIES = ["brca", "blca", "coadread", "hnsc", "stad"]

# Table 1 of the paper (c-index, 20x, DSS)
PAPER = {
    "MLP":   {"brca": 0.611, "blca": 0.627, "coadread": 0.625, "hnsc": 0.548, "stad": 0.586, "overall": 0.599},
    "SNN":   {"brca": 0.528, "blca": 0.584, "coadread": 0.521, "hnsc": 0.550, "stad": 0.565, "overall": 0.550},
    "S-MLP": {"brca": 0.512, "blca": 0.595, "coadread": 0.581, "hnsc": 0.542, "stad": 0.515, "overall": 0.549},
}


def run(model_name, modality, study, args):
    out_dir = f"omics_repro_seed{args.seed}_ep{args.epochs}"
    cmd = [
        sys.executable, "main.py",
        "--study", f"tcga_{study}", "--task", "survival",
        "--which_splits", "5foldcv", "--k", "5",
        "--type_of_path", "combine", "--modality", modality,
        "--data_root_dir", "none",  # unused by omics-only models
        "--label_file", f"datasets_csv/metadata/tcga_{study}.csv",
        "--omics_dir", f"datasets_csv/raw_rna_data/combine/{study}",
        "--results_dir", out_dir,
        "--batch_size", "1", "--opt", "radam", "--lr", "0.0005", "--reg", "0.001",
        "--max_epochs", str(args.epochs), "--seed", str(args.seed),
        "--alpha_surv", "0.5", "--weighted_sample",
        "--label_col", "survival_months_dss", "--bag_loss", "nll_surv", "--n_classes", "4",
        "--encoding_layer_1_dim", "8", "--encoding_layer_2_dim", "16", "--encoder_dropout", "0.25",
    ]
    print(f"\n=== {model_name} ({modality}) on {study.upper()} ===", flush=True)
    log_path = os.path.join("results", out_dir, f"log_{study}_{modality}.txt")
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        print(f"  FAILED - see {log_path}")
    else:
        with open(log_path) as f:
            print("  " + " | ".join(l.strip() for l in f if l.startswith("Final Val c-index")))


def summarize(args):
    out_dir = os.path.join("results", f"omics_repro_seed{args.seed}_ep{args.epochs}")
    rows = []
    for model_name, modality in MODELS.items():
        row = {"model": model_name}
        means = []
        for study in STUDIES:
            hits = glob.glob(os.path.join(out_dir, f"tcga_{study}_*modality_{modality}_*", "summary.csv"))
            if not hits:
                row[study] = "-"
                continue
            c = pd.read_csv(hits[0])["val_cindex"]
            means.append(c.mean())
            row[study] = f"{c.mean():.3f}±{c.std(ddof=0):.3f} (paper {PAPER[model_name][study]:.3f})"
        row["overall"] = (f"{sum(means)/len(means):.3f} (paper {PAPER[model_name]['overall']:.3f})"
                          if len(means) == len(STUDIES) else "-")
        rows.append(row)
    df = pd.DataFrame(rows).set_index("model")
    pd.set_option("display.width", 250)
    print("\nC-index, mean±std over 5 folds:\n")
    print(df.to_string())
    df.to_csv(os.path.join(out_dir, "comparison_vs_paper.csv"))
    print(f"\nSaved to {os.path.join(out_dir, 'comparison_vs_paper.csv')}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--studies", nargs="+", default=STUDIES, choices=STUDIES)
    p.add_argument("--models", nargs="+", default=list(MODELS), choices=list(MODELS))
    p.add_argument("--epochs", type=int, default=20)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--summarize_only", action="store_true")
    args = p.parse_args()

    if not args.summarize_only:
        for m in args.models:
            for s in args.studies:
                run(m, MODELS[m], s, args)
    summarize(args)
