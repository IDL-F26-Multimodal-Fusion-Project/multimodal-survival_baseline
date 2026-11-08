# B3: SNN on RNA only

## What was implemented

- Model: upstream `models/model_SNNOmics.py` unchanged, built through `survext/models/factory.py`
  (`configs/ablations/B3.yaml`, `model: snn`).
- Input: all Hallmark genes as one vector per patient, no slides and no clinical data. RNA
  scaling is `minmax_global`, fit on the training fold.
- Recipe: the same as R0 (`survext/train/train_survival.py`): RAdam (lr 5e-4, wd 1e-3), cosine
  schedule with 1 warm-up epoch, discrete-time NLL with alpha 0.5, batch 1, weighted sampler,
  4 bins with edges from the training fold, 20 epochs, test fold scored after the last epoch.
- Runs: LUAD, KIRC, UCEC × seeds 1, 2, 3 × hospital-held-out folds 0 to 4 = 45 trainings,
  commit `016ad37`, clean tree.

Files: `all_runs.csv` (one row per training), `all_runs_summary.csv`. Weights and predictions:
`/scratch/joyinola/indl_project/baselines/survext/B3/<cohort>/seed<s>/fold<k>/`.

## Result

Mean ± std over the 15 runs per cohort. The std mixes fold and seed variation.

| Cohort | C-index | IPCW c-index | IBS |
|---|---|---|---|
| LUAD | 0.617 ± 0.029 | 0.539 ± 0.073 | 0.238 ± 0.069 |
| KIRC | 0.657 ± 0.035 | 0.654 ± 0.031 | 0.215 ± 0.086 |
| UCEC | 0.590 ± 0.091 | 0.543 ± 0.169 | 0.158 ± 0.036 |

C-index per fold, mean of 3 seeds:

| Cohort | Fold 0 | Fold 1 | Fold 2 | Fold 3 | Fold 4 |
|---|---|---|---|---|---|
| LUAD | 0.591 | 0.593 | 0.622 | 0.658 | 0.622 |
| KIRC | 0.682 | 0.681 | 0.597 | 0.675 | 0.648 |
| UCEC | 0.602 | 0.647 | 0.438 | 0.572 | 0.693 |

## Notes

- B3 has the highest mean c-index of the three baselines on all three cohorts. See
  `../B6/README.md` for the comparison.
- UCEC is unstable: fold 2 is below chance (0.438), and fold 4 has an IPCW c-index of 0.243.
  Each UCEC test fold has only 16 or 17 deaths.
- Open question: mean final training loss is 0.055 on UCEC against 0.483 on LUAD and 0.630 on
  KIRC, with the same recipe. The cause has not been looked into.

## Final numbers (added 2026-11-08)
`results.md` (generated from `../final/`) now holds this baseline's final CV results, its random-fold
version (S1), the paired-bootstrap comparisons and the CPTAC external test. The diagnosis of why
SurvPath does not beat the SNN is in `../../docs/findings.md` (section 3).
