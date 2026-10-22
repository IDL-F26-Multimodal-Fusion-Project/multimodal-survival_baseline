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

Cohort list comes from config/cohorts.txt (repo root) instead of being hardcoded, so it now
includes luad/kirc/ucec alongside the original 5-cohort reproduction set. There is no Table 1
reference value for luad/kirc/ucec (the paper doesn't cover them) -- --summarize prints
"no paper ref." for those cells instead of a number, and label_file/omics_dir for them don't
exist yet either (see docs/audits/), so --task_id will fail for those cohorts until that data
is built. This is expected, not a bug in this script.
"""
import argparse
import glob
import os
import subprocess
import sys

import pandas as pd

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
with open(os.path.join(_REPO_ROOT, "config", "cohorts.txt")) as _f:
    STUDIES = [line.strip() for line in _f if line.strip() and not line.startswith("#")]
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

# Table 1 (c-index, 20x, DSS), by cohort. Only covers the paper's original 5 cohorts --
# luad/kirc/ucec have no reference value, so they are simply absent from each dict below.
# "overall" is each model's mean across whichever of these 5 cohorts a run actually covers.
PAPER = {
    "ABMIL": {"brca": 0.493, "blca": 0.518, "coadread": 0.630, "hnsc": 0.580, "stad": 0.550},
    "AMISL": {"brca": 0.500, "blca": 0.500, "coadread": 0.500, "hnsc": 0.518, "stad": 0.506},
    "TransMIL": {"brca": 0.530, "blca": 0.551, "coadread": 0.632, "hnsc": 0.523, "stad": 0.544},
    "ABMIL (Cat)": {"brca": 0.541, "blca": 0.562, "coadread": 0.592, "hnsc": 0.580, "stad": 0.523},
    "ABMIL (KP)": {"brca": 0.615, "blca": 0.566, "coadread": 0.584, "hnsc": 0.566, "stad": 0.525},
    "AMISL (Cat)": {"brca": 0.462, "blca": 0.518, "coadread": 0.510, "hnsc": 0.478, "stad": 0.538},
    "AMISL (KP)": {"brca": 0.533, "blca": 0.554, "coadread": 0.567, "hnsc": 0.516, "stad": 0.552},
    "TransMIL (Cat)": {"brca": 0.598, "blca": 0.630, "coadread": 0.539, "hnsc": 0.542, "stad": 0.536},
    "TransMIL (KP)": {"brca": 0.629, "blca": 0.625, "coadread": 0.566, "hnsc": 0.515, "stad": 0.552},
    "MCAT": {"brca": 0.652, "blca": 0.598, "coadread": 0.634, "hnsc": 0.531, "stad": 0.557},
    "SurvPath": {"brca": 0.655, "blca": 0.625, "coadread": 0.673, "hnsc": 0.600, "stad": 0.592},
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
            for study in STUDIES:
                pat = os.path.join(out, f"tcga_{study}_*_fusion_{fusion}_modality_{modality}_*", "summary.csv")
                hits = glob.glob(pat)
                if not hits:
                    row[study] = "-"
                    continue
                c = pd.read_csv(hits[0])["val_cindex"]
                means.append(c.mean())
                paper_val = PAPER.get(name, {}).get(study)
                ref = f"{paper_val:.3f}" if paper_val is not None else "no paper ref."
                row[study] = f"{c.mean():.3f}±{c.std(ddof=0):.3f} ({ref})"
            paper_vals = list(PAPER.get(name, {}).values())
            paper_overall = f"{sum(paper_vals)/len(paper_vals):.3f}" if paper_vals else "no paper ref."
            row["overall"] = f"{sum(means)/len(means):.3f} ({paper_overall})" if means else "-"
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
    p.add_argument("--feat_root", default=os.environ.get("FEATURES_ROOT", os.path.expandvars("$SCRATCH/idl_shared/features")))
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
