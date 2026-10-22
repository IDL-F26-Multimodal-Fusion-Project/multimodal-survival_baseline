# docs/folds.md: 5-fold CV split composition

Site-held-out folds (`splits/5foldcv/`): a deterministic **greedy, death-balancing** assignment of whole sites to folds. Sites are sorted by (deaths descending, patients descending, site code ascending); each site is then dropped whole into the fold currently lowest on (deaths, patients, fold index). No site is ever split across train/val, and every fold must end up with >=10% of the cohort's patients and >=10 deaths in val, or the cohort is skipped entirely rather than shipping a degenerate fold.

An earlier version used `StratifiedGroupKFold(groups=site, y=os_event)`, replaced because it balances event *rate* per fold, not fold *size* or *count* -- with a few sites dominating patient counts (e.g. KIRC's BP=139, B0=105 of 508 patients), it packed one KIRC fold down to 4 patients and 0 deaths, an undefined c-index. Greedily balancing death count directly avoids that. Per-fold val-set composition:

## tcga_luad

| fold | val patients | val deaths | val sites | death share |
|---|---|---|---|---|
| 0 | 123 | 32 | 4 | 26.0% |
| 1 | 52 | 33 | 4 | 63.5% |
| 2 | 104 | 32 | 10 | 30.8% |
| 3 | 78 | 33 | 6 | 42.3% |
| 4 | 104 | 32 | 9 | 30.8% |

## tcga_kirc

| fold | val patients | val deaths | val sites | death share |
|---|---|---|---|---|
| 0 | 105 | 70 | 1 | 66.7% |
| 1 | 139 | 38 | 1 | 27.3% |
| 2 | 69 | 26 | 1 | 37.7% |
| 3 | 73 | 18 | 2 | 24.7% |
| 4 | 122 | 17 | 13 | 13.9% |

## tcga_ucec

| fold | val patients | val deaths | val sites | death share |
|---|---|---|---|---|
| 0 | 107 | 16 | 10 | 15.0% |
| 1 | 58 | 17 | 4 | 29.3% |
| 2 | 116 | 16 | 4 | 13.8% |
| 3 | 107 | 16 | 9 | 15.0% |
| 4 | 113 | 16 | 3 | 14.2% |

## Folds flagged for a noisy c-index (<15 deaths in val)

None.
