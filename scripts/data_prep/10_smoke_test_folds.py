"""Smoke test for the splits built by 09_make_folds.py: load LUAD fold 0 the way
main.py does (SurvivalDatasetFactory.return_splits, same csv_path main.py builds for
--which_splits 5foldcv --split_dir splits --study tcga_luad --label_col
survival_months), CPU only, no training, and confirm the train/val sizes match
docs/folds.md.

Builds a minimal args Namespace instead of running main.py's full _process_args/
_prepare_for_experiment, since those also require WSI/results/training flags unrelated
to split loading -- return_splits only actually touches args.dataset_factory,
args.study, args.modality and args.data_root_dir (see datasets/dataset_survival.py
_get_split_from_df). modality="omics" so SurvivalDataset never needs WSI .pt files
(none are required for this check).

Usage (from repo root):
    source scripts/narval/env.sh
    python scripts/data_prep/10_smoke_test_folds.py
"""
import argparse
import os
import sys

import pandas as pd

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO_ROOT)

from datasets.dataset_survival import SurvivalDatasetFactory  # noqa: E402

STUDY = "tcga_luad"
FOLD = 0


def expected_sizes_from_folds_doc():
    doc_path = os.path.join(REPO_ROOT, "docs", "folds.md")
    with open(doc_path) as fh:
        lines = fh.readlines()

    in_luad_section = False
    for line in lines:
        if line.startswith("## tcga_luad"):
            in_luad_section = True
            continue
        if in_luad_section and line.startswith("## "):
            break
        if in_luad_section and line.startswith(f"| {FOLD} |"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            return int(cells[1])  # val patients

    raise ValueError(f"could not find tcga_luad fold {FOLD} row in {doc_path}")


def main():
    os.chdir(REPO_ROOT)  # signatures.csv etc. are read with repo-relative paths

    factory = SurvivalDatasetFactory(
        study=STUDY,
        label_file="datasets_csv/metadata/tcga_luad.csv",
        omics_dir="datasets_csv/raw_rna_data/hallmarks/luad",
        seed=1,
        print_info=True,
        n_bins=4,
        label_col="survival_months",
        is_mcat=False,
        is_survpath=True,
        type_of_pathway="hallmarks",
    )

    args = argparse.Namespace(
        dataset_factory=factory,
        study=STUDY,
        modality="omics",
        data_root_dir=None,
    )

    csv_path = os.path.join("splits", "5foldcv", "tcga_luad", f"splits_{FOLD}.csv")
    train_split, val_split = factory.return_splits(args, csv_path=csv_path, fold=FOLD)

    n_train, n_val = len(train_split), len(val_split)
    print(f"fold {FOLD}: loaded train={n_train}, val={n_val} patients from {csv_path}")

    all_splits = pd.read_csv(csv_path)
    csv_train_n = all_splits["train"].dropna().shape[0]
    csv_val_n = all_splits["val"].dropna().shape[0]
    assert n_train == csv_train_n, f"loaded train size {n_train} != csv train size {csv_train_n}"
    assert n_val == csv_val_n, f"loaded val size {n_val} != csv val size {csv_val_n}"
    print(f"PASS: loaded dataset sizes match the split CSV (train={csv_train_n}, val={csv_val_n})")

    expected_val = expected_sizes_from_folds_doc()
    assert n_val == expected_val, (
        f"val size {n_val} doesn't match docs/folds.md's tcga_luad fold {FOLD} val patients ({expected_val})"
    )
    print(f"PASS: val size matches docs/folds.md (val patients = {expected_val})")


if __name__ == "__main__":
    main()
