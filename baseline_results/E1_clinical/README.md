# E1: clinical data in SurvPath

## What and why
Add age, stage and grade to SurvPath (`survpath_ext`). **E1.1** clinical tokens inside the attention
(joined to the pathway group); **E1.2** late fusion (clinical tokens joined at the risk head); **E1.3**
E1.1 + training-time masking of variables (p = 0.3); **E1.4a/b** E1.1 without age / without stage
(E1.4c, without grade, not run on LUAD: TCGA-LUAD has no grade); **E1.5** control: E1.1 with clinical
values shuffled across patients. LUAD only (development cohort).

## Code
`survext/models/survpath_ext.py`, configs `E1.*.yaml` ([#22](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/22)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/E1.2.yaml --cohort <luad|kirc|ucec>
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```

## Checks
`survpath_ext` with every switch off (E1.0) gives metrics identical to R0 (same initialisation); a
test checks the same equality on synthetic data.

## Result (see results.md)
E1.2 late fusion: 0.596 vs R0 0.574, delta +0.022 [-0.011, +0.055] (not resolved on LUAD alone).
Clinical tokens inside the attention (E1.1) do not help; removing stage is the worst variant.

## Interpretation and limits
E1.2 was selected into F by the pre-set rule (folds won); its effect is confirmed on KIRC and UCEC
(see `../F_final_model/`), not on LUAD.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
