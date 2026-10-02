"""
Train/evaluate the SurvPath WSI, late-fusion and early-fusion baselines (Table 1) on pre-extracted features.

Every (encoder, cohort, model) combination is one "task", so a SLURM array can run them in parallel:
    python run_wsi_baselines.py --list                 # show all tasks and their ids
    python run_wsi_baselines.py --task_id 7 --feat_dir $SLURM_TMPDIR/feats   # run one task
    python run_wsi_baselines.py --summarize            # build the comparison tables

Settings follow the paper's supplement (RAdam, lr 5e-4, wd 1e-3, batch 1, DSS, 4 bins,
4,096 sampled patches in training / all patches at test, d = 256). The epoch count is not stated
in the paper: default 20 (code default), change with --epochs.
SurvPath and MCAT are run twice: as released ("released") and with --fix_omics_alignment ("fixed").
MOTCat is skipped: models/model_motcat.py is not in the released code.
"""
import argparse
import glob
import os
import subprocess
import sys

import pandas as pd

STUDIES = ["brca", "blca", "coadread", "hnsc", "stad"]
ENCODERS = {"ctranspath": 768, "uni": 1024}

# (table name, --modality, --fusion, alignment variant)
CONFIGS = [
    ("ABMIL", "abmil_wsi", None, None),
    ("AMISL", "deepmisl_wsi", None, None),
    ("TransMIL", "transmil_wsi", None, None),
    ("ABMIL (Cat)", "abmil_wsi_pathways", "concat", None),
    ("ABMIL (KP)", "abmil_wsi_pathways", "bilinear", None),
    ("AMISL (Cat)", "deepmisl_wsi_pathways", "concat", None),
    ("AMISL (KP)", "deepmisl_wsi_pathways", "bilinear", None),
    ("TransMIL (Cat)", "transmil_wsi_pathways", "concat", None),
    ("TransMIL (KP)", "transmil_wsi_pathways", "bilinear", None),
    ("MCAT", "coattn", "concat", "released"),
    ("MCAT", "coattn", "concat", "fixed"),
    ("SurvPath", "survpath", None, "released"),
    ("SurvPath", "survpath", None, "fixed"),
]

# Table 1 (c-index, 20x, DSS): BRCA, BLCA, COADREAD, HNSC, STAD, overall
PAPER = {
    "ABMIL": [0.493, 0.518, 0.630, 0.580, 0.550, 0.554],
    "AMISL": [0.500, 0.500, 0.500, 0.518, 0.506, 0.508],
    "TransMIL": [0.530, 0.551, 0.632, 0.523, 0.544, 0.556],
    "ABMIL (Cat)": [0.541, 0.562, 0.592, 0.580, 0.523, 0.560],
    "ABMIL (KP)": [0.615, 0.566, 0.584, 0.566, 0.525, 0.571],
    "AMISL (Cat)": [0.462, 0.518, 0.510, 0.478, 0.538, 0.501],
    "AMISL (KP)": [0.533, 0.554, 0.567, 0.516, 0.552, 0.544],
    "TransMIL (Cat)": [0.598, 0.630, 0.539, 0.542, 0.536, 0.569],
    "TransMIL (KP)": [0.629, 0.625, 0.566, 0.515, 0.552, 0.577],
    "MCAT": [0.652, 0.598, 0.634, 0.531, 0.557, 0.594],
    "SurvPath": [0.655, 0.625, 0.673, 0.600, 0.592, 0.629],
}


def all_tasks():
    return [(enc, study, cfg) for enc in ENCODERS for study in STUDIES for cfg in CONFIGS]


def results_name(enc, cfg, args):
    variant = cfg[3] or "na"
    return f"wsi_repro_{enc}_{variant}_seed{args.seed}_ep{args.epochs}"


def run_task(task_id, args):
    enc, study, (name, modality, fusion, variant) = all_tasks()[task_id]
    feat_dir = args.feat_dir or os.path.join(args.feat_root, enc, "pt_files")
    cmd = [
        sys.executable, "main.py",
        "--study", f"tcga_{study}", "--task", "survival", "--which_splits", "5foldcv", "--k", "5",
        "--type_of_path", "combine", "--modality", modality,
        "--data_root_dir", feat_dir,
        "--label_file", f"datasets_csv/metadata/tcga_{study}.csv",
        "--omics_dir", f"datasets_csv/raw_rna_data/combine/{study}",
        "--results_dir", results_name(enc, CONFIGS[CONFIGS.index((name, modality, fusion, variant))], args),
        "--batch_size", "1", "--opt", "radam", "--lr", "0.0005", "--reg", "0.001",
        "--max_epochs", str(args.epochs), "--seed", str(args.seed),
        "--alpha_surv", "0.5", "--weighted_sample",
        "--label_col", "survival_months_dss", "--bag_loss", "nll_surv", "--n_classes", "4",
        "--num_patches", "4096", "--wsi_projection_dim", "256", "--encoding_dim", str(ENCODERS[enc]),
        "--encoding_layer_1_dim", "8", "--encoding_layer_2_dim", "16", "--encoder_dropout", "0.25",
    ]
    if fusion:
        cmd += ["--fusion", fusion]
    if variant == "fixed":
        cmd += ["--fix_omics_alignment"]
    print(f"task {task_id}: {name} [{variant or '-'}] | {study.upper()} | {enc}\n" + " ".join(cmd), flush=True)
    sys.exit(subprocess.call(cmd))


def summarize(args):
    rows = []
    for enc in ENCODERS:
        for name, modality, fusion, variant in CONFIGS:
            out = os.path.join("results", results_name(enc, (name, modality, fusion, variant), args))
            row = {"encoder": enc, "model": name + (f" [{variant}]" if variant else "")}
            means = []
            for i, study in enumerate(STUDIES):
                pat = os.path.join(out, f"tcga_{study}_*_fusion_{fusion}_modality_{modality}_*", "summary.csv")
                hits = glob.glob(pat)
                if not hits:
                    row[study] = "-"
                    continue
                c = pd.read_csv(hits[0])["val_cindex"]
                means.append(c.mean())
                row[study] = f"{c.mean():.3f}±{c.std(ddof=0):.3f} ({PAPER[name][i]:.3f})"
            row["overall"] = (f"{sum(means)/5:.3f} ({PAPER[name][5]:.3f})" if len(means) == 5 else "-")
            rows.append(row)
    df = pd.DataFrame(rows)
    pd.set_option("display.width", 300)
    pd.set_option("display.max_colwidth", 30)
    for enc in ENCODERS:
        print(f"\n=== {enc}: c-index mean±std over 5 folds (paper Table 1 in brackets) ===")
        print(df[df.encoder == enc].drop(columns="encoder").set_index("model").to_string())
    path = os.path.join("results", f"wsi_comparison_vs_paper_seed{args.seed}_ep{args.epochs}.csv")
    df.to_csv(path, index=False)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--list", action="store_true")
    p.add_argument("--task_id", type=int)
    p.add_argument("--summarize", action="store_true")
    p.add_argument("--feat_dir", default=None, help="folder with the .pt files for this task's encoder")
    p.add_argument("--feat_root", default=os.path.expandvars("$SCRATCH/survpath_features"))
    p.add_argument("--epochs", type=int, default=20)
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()
    if a.list:
        for i, (enc, study, (name, _, _, variant)) in enumerate(all_tasks()):
            print(f"{i:3d}  {enc:10s} {study:9s} {name}" + (f" [{variant}]" if variant else ""))
    elif a.task_id is not None:
        run_task(a.task_id, a)
    elif a.summarize:
        summarize(a)
    else:
        p.print_help()
