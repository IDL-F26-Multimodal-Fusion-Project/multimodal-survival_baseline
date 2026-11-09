# B6: SurvPath on slides and RNA (R0)

B6 is the same run as the reference config R0, so `config_id` in the CSVs is `R0`.

## What was implemented

- Model: upstream `models/model_SurvPath.py` unchanged, built through
  `survext/models/factory.py` (`configs/ablations/R0.yaml`, `model: survpath`).
- Input: frozen UNI tile features and 50 Hallmark pathway tokens. 4,096 random patches per
  patient per epoch in training, all patches at test. No clinical data.
- Recipe (`survext/train/train_survival.py`): RAdam (lr 5e-4, wd 1e-3), cosine schedule with
  1 warm-up epoch, discrete-time NLL with alpha 0.5, batch 1, weighted sampler, 4 bins with
  edges from the training fold, 20 epochs, test fold scored after the last epoch.
- Runs: LUAD, KIRC, UCEC × seeds 1, 2, 3 × hospital-held-out folds 0 to 4 = 45 trainings,
  commit `016ad37`, clean tree.

Files: `all_runs.csv` (one row per training), `all_runs_summary.csv`. Weights and predictions:
`/scratch/joyinola/indl_project/baselines/survext/R0/<cohort>/seed<s>/fold<k>/`.

## Result

Mean ± std over the 15 runs per cohort. The std mixes fold and seed variation.

| Cohort | C-index | IPCW c-index | IBS |
|---|---|---|---|
| LUAD | 0.574 ± 0.053 | 0.555 ± 0.068 | 0.268 ± 0.054 |
| KIRC | 0.601 ± 0.090 | 0.582 ± 0.083 | 0.263 ± 0.096 |
| UCEC | 0.556 ± 0.075 | 0.492 ± 0.106 | 0.163 ± 0.044 |

C-index per fold, mean of 3 seeds:

| Cohort | Fold 0 | Fold 1 | Fold 2 | Fold 3 | Fold 4 |
|---|---|---|---|---|---|
| LUAD | 0.574 | 0.550 | 0.577 | 0.530 | 0.638 |
| KIRC | 0.547 | 0.701 | 0.595 | 0.672 | 0.489 |
| UCEC | 0.495 | 0.622 | 0.472 | 0.592 | 0.598 |

## B3, B4 and B6 compared

| Cohort | B3 SNN (RNA) | B4 ABMIL (slides) | B6 SurvPath (both) |
|---|---|---|---|
| LUAD | **0.617** | 0.546 | 0.574 |
| KIRC | **0.657** | 0.621 | 0.601 |
| UCEC | **0.590** | 0.547 | 0.556 |

Paired c-index difference, B6 minus B3, plus Wilcoxon p-values at two levels:

| Cohort | Mean diff | Folds B6 wins | p, 15 fold × seed pairs | p, 5 fold means |
|---|---|---|---|---|
| LUAD | −0.043 | 1 of 5 | 0.030 | 0.125 |
| KIRC | −0.056 | 1 of 5 | 0.083 | 0.313 |
| UCEC | −0.034 | 2 of 5 | 0.124 | 0.438 |

Paired c-index difference, B6 minus B4:

| Cohort | Mean diff | Folds B6 wins | p, 15 fold × seed pairs | p, 5 fold means |
|---|---|---|---|---|
| LUAD | +0.028 | 4 of 5 | 0.229 | 0.313 |
| KIRC | −0.020 | 2 of 5 | 0.421 | 0.625 |
| UCEC | +0.009 | 2 of 5 | 0.978 | 0.813 |

How to read this:

- The fusion model does not beat the RNA-only model on any cohort. It is also not clearly better
  than the slides-only model.
- This does not show that B3 is significantly better. The 15 pairs share the same 5 test folds,
  so they are not independent and their p-values run too low. With 5 fold means the smallest
  possible two-sided p is 0.0625, so that test cannot reach 0.05 here.
- Five folds drive the B3 lead: KIRC 0 and 4, UCEC 0 and 4, and LUAD 3 (differences of −0.095 to
  −0.159). The other 10 folds are all within 0.05.

## Checks

- All 135 B3, B4 and B6 runs finished with no failures and no NaN metrics.
- Harrell c-index recomputed from every `predictions.csv` matches `metrics.json`.
- In all 3 cohorts, every fold has no shared case or hospital site between train and test, and
  every case is tested exactly once.
- LUAD seed 1 reproduces the R0 check exactly on fold 0 (0.5928), and its seed mean is 0.572. The
  earlier main.py SurvPath LUAD result was 0.572 ± 0.058.

## Open questions

1. B6 overfits: mean final training loss is 0.008 to 0.047, down from about 1.1 at epoch 0, while
   test scores stay near 0.55 to 0.60. Whether this explains the gap to B3 is untested. Only the
   last epoch is scored, and any change of stopping point must be chosen on
   `inner_validation_split`, never the test fold.
2. Test folds differ a lot. KIRC fold 0 has 70 deaths in 105 patients and fold 4 has 17 in 122;
   UCEC has only 16 or 17 deaths per fold. Differences on these folds are noisy.

## Final numbers (added 2026-11-08)
`results.md` (generated from `../final/`) now holds this baseline's final CV results, its random-fold
version (S1), the paired-bootstrap comparisons and the CPTAC external test. The diagnosis of why
SurvPath does not beat the SNN is in `../../docs/findings.md` (section 3).
`late_fusion_b3_b4.csv`: the rank-average of B3 and B4 predictions per fold and seed (slides add at most +0.007 over B3).
