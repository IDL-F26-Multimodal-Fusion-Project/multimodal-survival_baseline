# survext: extension and ablation code

All new modelling work for the final report lives in `survext/`. The upstream SurvPath
code (`main.py`, `datasets/`, `models/`, `utils/`) stays as it is, so our earlier LUAD and
reproduction numbers can still be re-run. survext imports the upstream model classes
(SurvPath, ABMIL, SNN), the loss (`utils/loss_func.py`) and RAdam, and adds its own data
pipeline, training loop and evaluation.

## Layout

| Path | What it does |
|---|---|
| `survext/data/cohort.py` | Loads one cohort keyed by case_id: labels, slides per patient, RNA, 50 pathway gene lists, clinical codes (stage I–IV/unknown, grade G1–G4/unknown), fold splits, inner validation split by hospital |
| `survext/data/bins.py` | Bin edges from the **training fold only** (`bin_mode: fold`); `bin_mode: global` reproduces main.py for ablation S2 |
| `survext/data/scaling.py` | RNA scaling fit on the training fold. `minmax_global` = main.py (one min/max over all genes, not per gene); `zscore_gene`, `rank` for A2 |
| `survext/data/dataset.py` | One item per patient; 4,096 fresh random patches per draw in training (no duplicates, zero-padded like main.py), all patches at test; weighted sampler over (bin, censorship) classes like main.py |
| `survext/models/factory.py` | Builds `survpath`, `abmil`, `snn` from `models/` and runs a forward pass. Extensions get added here |
| `survext/train/train_survival.py` | One model × one fold × one seed. Same recipe as our main.py runs |
| `survext/eval/metrics.py` | The single evaluation module: Harrell c-index, IPCW c-index, IBS (main.py time points, last one capped at the 80th percentile of training follow-up) |
| `survext/eval/stats.py` | Mean ± std, paired comparison with Wilcoxon (pairs = fold × seed), bootstrap CI |
| `survext/eval/collect.py` | Merges every run into `all_runs.csv` + `all_runs_summary.csv` |
| `survext/augment/` | Empty for now; augmentations A1–A3 and modality dropout go here (week 1) |
| `configs/ablations/*.yaml` | One file per board ID. Only keys that differ from `R0` |
| `jobs/survext/submit.sh` | One GPU job per (fold, seed) |
| `survext/train/run_batch.py` | Many trainings in one GPU job; skips finished runs, keeps going past a failure |
| `jobs/survext/submit_baselines.sh` | B3, B4, B6 on all cohorts: 135 trainings in 6 GPU jobs |
| `baseline_results/<B3,B4,B6>/` | Committed metrics CSVs and notes for each baseline. Weights stay in `$RESULTS_ROOT` |
| `tests/test_survext.py` | CPU checks on synthetic data + the real LUAD files |

## What differs from main.py, on purpose

1. **Bin edges per training fold** (no test-fold leakage). Set `bin_mode: global` to get the old behaviour.
2. **Seeds** for Python, NumPy, torch and the sampler; `--seed` per run.
3. **RNA always matched by case_id** (no `--fix_omics_alignment` flag needed).
4. **Metrics that fail are recorded as NaN with the error**, not silently set to 0.
5. **One record per run** (`metrics.json`, `predictions.csv`, `train_log.csv`) with the git commit.

## Running on Narval

```bash
source scripts/narval/env.sh
python -m pytest -q tests/test_survext.py            # login node is fine, CPU only, < 1 min

# R0 check: SurvPath on LUAD, seed 1, all 5 folds
bash jobs/survext/submit.sh configs/ablations/R0.yaml luad "1" "0 1 2 3 4"

# when the jobs finish
python -m survext.eval.collect --results_root "$RESULTS_ROOT"
```

Output: `$RESULTS_ROOT/survext/<config_id>/<cohort>/seed<s>/fold<k>/`.

Add a new ablation: copy `configs/ablations/R0.yaml`, give it the board ID as
`config_id`, change one key, submit it with the same seeds and folds as R0, then
`python -m survext.eval.collect --compare R0 <ID> --cohort luad`.

## Notes

- LUAD has 452 patients here, not 461: `tcga_luad_available.csv` drops the 9 patients
  whose slides have no features. Our earlier main.py LUAD runs used the same file.
- The splits' `val` column is the held-out **test** fold. For choosing rates or λ use
  `inner_validation_split` (whole hospitals out of the training fold), never the test fold.
