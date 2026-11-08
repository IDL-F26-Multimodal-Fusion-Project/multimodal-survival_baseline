# A1-A3: slide and RNA augmentations, within-bin mixup

## What and why
Training-only augmentations. A1 (slides): 1,024 patches per epoch, patch masking, feature noise,
slide drop, feature dropout. A2 (RNA): pathway masking, gene dropout, RNA noise; A2.4 / A2.5 change
the RNA scaling (rank, per-gene z-score). A3.1: within-bin mixup. LUAD.

## Code
`survext/augment/{wsi,rna,mixup}.py` ([#25](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/25), [#26](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/26), [#27](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/27)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/A1.2.yaml --cohort <luad|kirc|ucec>
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```

## Checks
With every augmentation off, R0's metrics are identical to the original R0. A smoke test caught a
crash in A1.4 slide drop (legacy numpy random API), fixed and tested before the real runs ([#27](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/27)).

## Result (see results.md)
No augmentation beats R0 (all intervals include 0); the largest point estimate is a scaling change
(A2.5, +0.011).

## Interpretation
Feature-level augmentation does not address what limits the slide branch (see A4 and the encoder
results).

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
