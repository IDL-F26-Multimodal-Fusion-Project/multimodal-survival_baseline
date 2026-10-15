# datasets/

`dataset_survival.py` defines `SurvivalDatasetFactory`, which joins a cohort's clinical
CSV, metadata CSV (slides + survival/censorship labels), RNA/pathway CSVs, and extracted
patch features into the PyTorch datasets `main.py` trains on, split by fold via
`return_splits`.

**How to run:** not run directly; constructed by `main.py` from `--study`, `--label_file`,
`--omics_dir`, `--split_dir` and related flags.

**Inputs -> outputs:** `datasets_csv/` + `splits/` + a features folder, in -> per-fold
train/val `torch.utils.data.Dataset` objects, out.

Owner: Samuel, Peter (labels and folds feed this directly).
