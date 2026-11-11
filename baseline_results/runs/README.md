# Per-run results

Copied from `$RESULTS_ROOT` on Narval (`/scratch/joyinola/indl_project/baselines/`) so every table,
bootstrap and figure can be recomputed without cluster access. Same folder layout as `$RESULTS_ROOT`.

| Folder | What |
|---|---|
| `survext/<config>/<cohort>/seed<s>/fold<k>/` | hospital-held-out CV runs (all R, B, D, E, A, S, X configs) |
| `external/survext/<config>/<cohort>/seed<s>/foldall/` | all-TCGA fits (fold -1) used for the CPTAC external test |
| `external_scores/<config>/` | scores of those fits on the matching CPTAC cohort |
| `b7/{aligned,misaligned}_luad/seed<s>/` | B7 misalignment runs from SurvPath's `main.py` (`split_<k>_results.pkl` + run settings) |

Files per run:
- `predictions.csv`: one row per test patient (`case_id, time, event, bin, risk, S0..S3`). The input to
  `survext.analysis.paired_bootstrap`, `tables` and the calibration figures.
- `metrics.json`: c-index, IPCW c-index, IBS, bin edges, sample counts, git commit and the full config.
- `train_log.csv`: per-epoch training loss (and inner-validation c-index where used).

Not in git (on the S3 backup only, `s3://idl-survival-backup-2026/results/indl_project/baselines/`):
model checkpoints (`model.pt`, `fold_state.pt`, B7 `s_<k>_checkpoint.pt`), pooled slide embeddings
(`pooled/*.csv.gz`), and Slurm logs. Checkpoints exist for the all-TCGA fits and the runs that set
`save_checkpoint`; the other CV runs were not checkpointed (`save_checkpoint: false`).

To use these files instead of Narval: `export RESULTS_ROOT=$PWD/baseline_results/runs`.
