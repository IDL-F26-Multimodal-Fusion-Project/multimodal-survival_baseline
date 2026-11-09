# A4: Macenko stain normalisation

## What and why
Slides carry hospital signal (S6). A4 normalises each slide's stain before UNI: one Macenko fit per
slide on 64 tissue tiles, every tile mapped to the standard reference stain; same tiles as the
original features. A4.1 = R0 and A4.2 = F on the normalised features, 3 cohorts, and on CPTAC.

## Code
`wsi_pipeline/tile_embed/stain.py`, `embed_slides.py --stain-norm macenko` ([#39](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/39)); configs
`A4.1.yaml`, `A4.2.yaml` ([#36](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/36)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/A4.1.yaml --cohort <luad|kirc|ucec> \
  --features_dir $SCRATCH/indl_project/features/uni_macenko/pt_files
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```

## Checks (`a4_feature_checks.csv`)
No slide failed the stain fit; normalised features have the same tiles as the originals (60 of 60
per cohort); they differ from the originals by a similar amount in every cohort (mean cosine
0.75 / 0.75 / 0.79). QC strips (raw vs normalised) were inspected on TCGA and CPTAC slides.

## Result (see results.md, `s6_site_probe_with_macenko.csv`)
- Hospital signal (S6): balanced accuracy 0.846 / 0.901 / 0.836 -> 0.739 / 0.854 / 0.790; chance
  0.07-0.10. Partly removed.
- Within TCGA: no gain for SurvPath or F, except SurvPath on LUAD falls to 0.510 (-0.063 [-0.102,
  -0.026]).
- CPTAC: SurvPath rises on all three cohorts, resolved on UCEC (0.465 -> 0.616; +0.151 [0.027, 0.281]);
  F changes by -0.002 to +0.029 (not resolved).

## Interpretation and limits
Stain is one source of the hospital signal, not the only one. Normalisation helps most on new
hospitals. The LUAD drop has no pipeline cause we could find; a possible, untested reason is that
Macenko maps black anthracotic pigment (common in lung) to a nucleus-like purple.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
