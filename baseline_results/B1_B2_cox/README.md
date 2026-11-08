# B1 / B2: Cox baselines (clinical; elastic-net on RNA)

## What and why
The non-deep baselines every model must beat. **B1**: Cox proportional hazards on age (scaled,
training-median imputation), stage and grade (one-hot, "unknown" as its own level; constant
columns dropped, e.g. grade on LUAD), small ridge penalty (alpha 0.01). **B2**: elastic-net Cox on
all protein-coding genes (log2 TPM + 1, z-scored on the training fold). **B2h**: the same on the 4,241
Hallmark genes the SNN sees. For B2/B2h, l1 ratio and penalty are chosen by 3-fold CV inside the
training fold with whole hospitals held out. Deterministic: one run per fold (5 runs). S1_B1/B2/B2h:
the same on random folds.

## Code
`survext/baselines/cox.py` ([#28](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/28); random folds and S1 records [#45](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/45)). CPTAC refit on
all TCGA: `survext/eval/external.py` ([#32](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/32)).
```bash
python -m survext.baselines.cox --cohort <luad|kirc|ucec>                  # B1, B2, B2h
python -m survext.baselines.cox --cohort <cohort> --random_folds          # S1_B1, S1_B2, S1_B2h
python -m survext.eval.external --tcga <cohort> --cox B1 B2h              # CPTAC
```
## Checks
The B2 refit diverged on one KIRC fold (single-penalty fit without warm start); fixed by refitting
along the penalty path and stepping back to a larger penalty if needed (commit in [#28](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/28)); all
cohorts were rerun with the fix.

## Result (see results.md)
B1 is the best model in the project: 0.658 / 0.724 / 0.768 (LUAD / KIRC / UCEC) in CV and 0.650 /
0.741 / 0.688 on CPTAC. It beats SurvPath (R0) in CV on all three cohorts with intervals excluding 0.
B2h is at or above the SNN (B3) on all three cohorts.

## Interpretation and limits
Stage-based clinical Cox is the bar no deep model clears within TCGA. Its IBS is computed from its
continuous survival curve while deep models use a 4-bin curve, so IBS is not strictly comparable
across the two families.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
