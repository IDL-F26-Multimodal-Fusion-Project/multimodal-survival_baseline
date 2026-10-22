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

## Folds flagged for a noisy c-index (<15 deaths in val)

- tcga_luad fold 0 (10 deaths)
