# Slide encoders: ResNet-50 and CTransPath vs UNI

## What and why
Does the tile encoder matter? **B5** / **D1**: ABMIL / SurvPath on ImageNet ResNet-50 features (LUAD).
**B5c** / **D1c** / **Fc**: ABMIL / SurvPath / F on CTransPath features (the SurvPath paper's encoder;
3 cohorts). CTransPath was added after F was chosen, so Fc is **exploratory**.

## Code
Configs `configs/ablations/{B5,D1,B5c,D1c,Fc}.yaml` ([#21](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/21), [#31](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/31), [#43](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/43));
extraction with `wsi_pipeline/tile_embed/embed_slides.py --encoder <resnet50|ctranspath>`
(`--slide-list` for CPTAC, [#38](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/38)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/D1c.yaml --cohort <luad|kirc|ucec> \
  --features_dir $SCRATCH/indl_project/features/ctranspath/pt_files
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```

## Checks
Our CTransPath weights reproduce the CTransPath features of our SurvPath reproduction exactly
(re-embedded slide, max difference 0.0); same for UNI. ResNet-50 CPTAC features use the same
tiles as UNI (40 of 40 slides checked).

## Result (see results.md, `ctranspath_comparisons.csv`, `cptac_ctranspath.csv`, `train_loss_by_encoder_luad.csv`)
- With UNI, every slide model drives training loss to about 0.01; with ResNet-50 (about 0.95) or
  CTransPath (0.05-0.38) it does not, yet ABMIL and SurvPath score about the same as with UNI (no
  difference resolved). Memorisation depends on the encoder; slide-model performance does not.
- Fc (F on CTransPath) is the best deep model: 0.613 / 0.706 / 0.709 in CV; on CPTAC 0.602 / 0.764 /
  0.668, not distinguishable from clinical Cox on any CPTAC cohort.

## Interpretation and limits
The encoder helps the fused model (F), not the slide branch alone. Fc is post hoc: several F variants
were evaluated on CPTAC, so choosing the best of them there would be selection on the test set.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
