# docs/folds.md: 5-fold CV split composition

Site-held-out folds (`splits/5foldcv/`): `StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=1)`, grouped by tissue source site, stratified on os_event. Per-fold val-set composition:

## tcga_luad

| fold | val patients | val deaths | val sites | death share |
|---|---|---|---|---|
| 0 | 45 | 10 | 2 | 22.2% ⚠️ <15 deaths |
| 1 | 78 | 33 | 5 | 42.3% |
| 2 | 52 | 21 | 7 | 40.4% |
| 3 | 132 | 45 | 9 | 34.1% |
| 4 | 154 | 53 | 10 | 34.4% |

## tcga_kirc

| fold | val patients | val deaths | val sites | death share |
|---|---|---|---|---|
| 0 | 4 | 0 | 1 | 0.0% ⚠️ <15 deaths |
| 1 | 225 | 55 | 8 | 24.4% |
| 2 | 27 | 3 | 3 | 11.1% ⚠️ <15 deaths |
| 3 | 112 | 73 | 4 | 65.2% |
| 4 | 140 | 38 | 2 | 27.1% |

## tcga_ucec

| fold | val patients | val deaths | val sites | death share |
|---|---|---|---|---|
| 0 | 39 | 8 | 3 | 20.5% ⚠️ <15 deaths |
| 1 | 135 | 23 | 6 | 17.0% |
| 2 | 11 | 4 | 3 | 36.4% ⚠️ <15 deaths |
| 3 | 187 | 32 | 10 | 17.1% |
| 4 | 129 | 14 | 8 | 10.9% ⚠️ <15 deaths |

## Folds flagged for a noisy c-index (<15 deaths in val)

- tcga_luad fold 0 (10 deaths)
- tcga_kirc fold 0 (0 deaths)
- tcga_kirc fold 2 (3 deaths)
- tcga_ucec fold 0 (8 deaths)
- tcga_ucec fold 2 (4 deaths)
- tcga_ucec fold 4 (14 deaths)
