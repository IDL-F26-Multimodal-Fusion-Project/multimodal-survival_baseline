# S: evaluation and robustness checks

## What and why
- **S1** hospital-held-out vs random folds (B3, B4, R0, F, Cox).
- **S2** bins from all patients (old main.py) vs training-fold bins.
- **S3** fold-to-fold vs seed-to-seed spread (`../final/s3_variance.csv`).
- **S4** missing-modality test (see `../E2_modality_dropout/`, `../final/s4_missing.csv`).
- **S5** calibration at 12 / 24 / 36 months by risk tertile (`../final/figures/s5_calibration*.csv`,
  `calibration_<cohort>.png`).
- **S6** can a slide predict its hospital? (`s6_site_probe.csv`).
- **S7** fold-bootstrap CIs (main table) and the paired patient bootstrap (`../final/paired_bootstrap.csv`).

## Code
S1 configs and random-fold Cox ([#21](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/21), [#45](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/45)); S6 `survext/analysis/site_probe.py` ([#29](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/29));
tables / S3 / S7 `survext/analysis/tables.py` ([#33](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/33)); S5 `survext/analysis/figures.py` ([#34](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/34));
paired bootstrap `survext/analysis/paired_bootstrap.py` ([#44](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/44)).

## Result (see results.md and the files above)
- S6: pooled UNI slide features predict the hospital with balanced accuracy 0.846 / 0.901 / 0.836
  (chance 0.067 / 0.100 / 0.071); RNA 0.149 / 0.375 / 0.237.
- S1: random folds raise every model on KIRC, clinical Cox included (fold composition: two
  hospitals hold 48% of KIRC patients); the slide model gains most on UCEC.
- S2: global bins 0.555 vs 0.574 (the old bin leak did not inflate results).
- S5: deep models predict too-low survival for high-risk patients (worst R0 and F on LUAD); the SNN is
  best calibrated.

## Limits
S6 shows slides identify the hospital, not why: some of it may be case mix rather than technique;
the RNA control and the partial drop with stain normalisation point to a large technical part.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
