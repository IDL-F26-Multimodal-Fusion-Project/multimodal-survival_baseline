# B7: SurvPath with the released RNA misalignment

## What and why
In the released SurvPath code, `survpath` fetches each patient's RNA by row position, not by
patient (`datasets/dataset_survival.py:661`), so patients get other patients' RNA; the omics-only
baselines fetch it by case_id. B7 runs SurvPath through `main.py` on LUAD with the bug
(misaligned) and with `--fix_omics_alignment` (aligned), same arguments, seeds 1-3, 5 folds.

## Code
`jobs/2026-11-07_simbiat_b7_misalignment/run.sh` ([#21](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/21)). Aligned seed 1 is the earlier run in
`jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/`.

## Result
`b7_per_fold.csv` (one row per variant, seed, fold): aligned 0.572 / 0.543 / 0.565 (mean 0.560),
misaligned 0.561 / 0.528 / 0.585 (mean 0.558).

## Interpretation and limits
Scrambling the RNA leaves SurvPath's c-index unchanged on LUAD: SurvPath is not using the RNA here.
This is consistent with the SurvPath paper's model beating its RNA baselines while fed misaligned
RNA, but we did not rerun the paper's own cohorts, so for them it is a likely explanation, not a
tested one. main.py uses global bins and its own seeding, so compare B7 only within itself.
