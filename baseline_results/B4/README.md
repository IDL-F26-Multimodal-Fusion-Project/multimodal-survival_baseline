# B4: ABMIL on slides only

## What was implemented

- Model: upstream `models/model_ABMIL.py` unchanged with `fusion=None`, built through
  `survext/models/factory.py` (`configs/ablations/B4.yaml`, `model: abmil`).
- Input: frozen UNI tile features ([N, 1024]), no RNA signal and no clinical data. 4,096 random
  patches per patient per epoch in training, all patches at test.
- Recipe: the same as R0 (`survext/train/train_survival.py`): RAdam (lr 5e-4, wd 1e-3), cosine
  schedule with 1 warm-up epoch, discrete-time NLL with alpha 0.5, batch 1, weighted sampler,
  4 bins with edges from the training fold, 20 epochs, test fold scored after the last epoch.
- Runs: LUAD, KIRC, UCEC × seeds 1, 2, 3 × hospital-held-out folds 0 to 4 = 45 trainings,
  commit `016ad37`, clean tree.

Files: `all_runs.csv` (one row per training), `all_runs_summary.csv`. Weights and predictions:
`/scratch/joyinola/indl_project/baselines/survext/B4/<cohort>/seed<s>/fold<k>/`.

## Result

Mean ± std over the 15 runs per cohort. The std mixes fold and seed variation.

| Cohort | C-index | IPCW c-index | IBS |
|---|---|---|---|
| LUAD | 0.546 ± 0.066 | 0.515 ± 0.060 | 0.257 ± 0.083 |
| KIRC | 0.621 ± 0.069 | 0.596 ± 0.071 | 0.233 ± 0.112 |
| UCEC | 0.547 ± 0.070 | 0.480 ± 0.091 | 0.170 ± 0.062 |

C-index per fold, mean of 3 seeds:

| Cohort | Fold 0 | Fold 1 | Fold 2 | Fold 3 | Fold 4 |
|---|---|---|---|---|---|
| LUAD | 0.550 | 0.547 | 0.640 | 0.464 | 0.529 |
| KIRC | 0.609 | 0.631 | 0.540 | 0.731 | 0.596 |
| UCEC | 0.525 | 0.573 | 0.483 | 0.518 | 0.637 |

## Notes

- LUAD agrees with our earlier main.py ABMIL run: 0.546 here against 0.548
  (`jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/abmil_luad_summary_all.csv`).
- B4 overfits hard: mean final training loss is 0.002 to 0.012, down from about 1.1 at epoch 0.
  No early stopping is used, by design of the shared recipe.
- KIRC fold 2 has the same c-index for seeds 2 and 3 (0.53153). This is a coincidence, not a
  duplicated run: the checkpoints differ and the risk scores correlate at 0.80. With 69 patients
  the score is a fraction over few comparable pairs (295/555).

## Final numbers (added 2026-11-08)
`results.md` (generated from `../final/`) now holds this baseline's final CV results, its random-fold
version (S1), the paired-bootstrap comparisons and the CPTAC external test. The diagnosis of why
SurvPath does not beat the SNN is in `../../docs/findings.md` (section 3).
