"""Collect per-fold SurvPath results into one table.

Each fold is a separate main.py run (--k_start i --k_end i+1), so each writes its own
summary_partial_<i>_<i+1>.csv (or summary.csv for an all-folds run) somewhere under
results/<run>/fold_<i>/. This script finds them all, prints per-fold c-index and
integrated Brier score next to the fold's validation patients and deaths, plus
mean +- sd across folds, and writes <results_root>/<run>/summary_all.csv.

Validation patients/deaths are shown twice: as planned in docs/folds.md, and as actually
used (split file intersected with the label file, so patients dropped for missing
features are not counted).

Usage (repo root):
    python scripts/collect_fold_results.py
    python scripts/collect_fold_results.py --run survpath_luad --study tcga_luad \
        --label_file datasets_csv/metadata/tcga_luad_available.csv
    python scripts/collect_fold_results.py --results_root "$RESULTS_ROOT" --run abmil_luad
"""
import argparse
import glob
import os
import re

import pandas as pd


def read_folds_doc(path, study):
    """Parse the val patients/deaths table for one study from docs/folds.md."""
    rows, in_section = {}, False
    for line in open(path):
        if line.startswith("## "):
            in_section = line.strip() == f"## {study}"
            continue
        m = re.match(r"\|\s*(\d+)\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|", line)
        if in_section and m:
            fold, pts, deaths = map(int, m.groups())
            rows[fold] = (pts, deaths)
    return rows


def used_counts(split_dir, label_file, fold):
    """Val patients and deaths actually seen by main.py for this fold."""
    split = pd.read_csv(os.path.join(split_dir, f"splits_{fold}.csv"))
    labels = pd.read_csv(label_file).drop_duplicates("case_id")
    val = labels[labels.case_id.isin(split["val"].dropna())]
    return len(val), int((val.censorship == 0).sum())


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--run", default="survpath_luad", help="subfolder of --results_root")
    p.add_argument("--results_root", default="results",
                   help="folder holding <run>/fold_*/ (e.g. $RESULTS_ROOT when runs used an absolute --results_dir)")
    p.add_argument("--study", default="tcga_luad")
    p.add_argument("--label_file", default="datasets_csv/metadata/tcga_luad_available.csv")
    p.add_argument("--split_dir", default=None, help="default: splits/5foldcv/<study>")
    p.add_argument("--folds_doc", default="docs/folds.md")
    args = p.parse_args()
    split_dir = args.split_dir or os.path.join("splits", "5foldcv", args.study)
    run_dir = os.path.join(args.results_root, args.run)

    planned = read_folds_doc(args.folds_doc, args.study)
    frames = []
    for path in sorted(glob.glob(os.path.join(run_dir, "fold_*", "**", "summary*.csv"), recursive=True)):
        df = pd.read_csv(path, index_col=0)
        df["source"] = os.path.relpath(path, run_dir)
        frames.append(df)
    if not frames:
        raise SystemExit(f"no summary*.csv found under {run_dir}/fold_*")

    res = pd.concat(frames, ignore_index=True).rename(columns={"folds": "fold"})
    dup = res.fold[res.fold.duplicated()].tolist()
    if dup:
        raise SystemExit(f"fold(s) {dup} have more than one summary file:\n{res[['fold', 'source']]}")
    res = res.sort_values("fold").reset_index(drop=True)

    res["val_patients_planned"] = res.fold.map(lambda f: planned.get(f, (None, None))[0])
    res["val_deaths_planned"] = res.fold.map(lambda f: planned.get(f, (None, None))[1])
    used = res.fold.map(lambda f: used_counts(split_dir, args.label_file, f))
    res["val_patients_used"] = [u[0] for u in used]
    res["val_deaths_used"] = [u[1] for u in used]

    show = ["fold", "val_cindex", "val_IBS", "val_patients_planned", "val_deaths_planned",
            "val_patients_used", "val_deaths_used"]
    print(res[show].to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print()
    for col in ["val_cindex", "val_IBS"]:
        print(f"{col:11s} mean +- sd (n={res[col].notna().sum()}): "
              f"{res[col].mean():.4f} +- {res[col].std(ddof=1):.4f}")
    # core_utils._calculate_metrics returns exactly 0. when a sksurv metric raises
    for col in ["val_IBS", "val_cindex_ipcw", "val_iauc"]:
        bad = res.fold[res[col] == 0].tolist()
        if bad:
            print(f"WARNING: {col} is exactly 0 for fold(s) {bad}: metric computation failed (see that fold's log)")
    missing = sorted(set(range(5)) - set(res.fold))
    if missing:
        print(f"WARNING: no results for fold(s) {missing}")

    out = os.path.join(run_dir, "summary_all.csv")
    res.to_csv(out, index=False)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
