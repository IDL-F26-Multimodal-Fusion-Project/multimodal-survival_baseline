# D: design ablations

## What and why
SurvPath design choices, LUAD: **D2** 331 "combine" pathways (Reactome + Hallmark) instead of 50;
**D3a / D3b** RNA branch only / slide branch only; **D4a / D4b** 2 attention heads / 2 attention blocks;
**D5a / D5b** NLL loss alpha 0 / 0.9 (R0: 0.5); **D6** 8 time bins; **D_IV** R0 trained without about 20% of
its hospitals (inner validation set); **D_ES** D_IV + early stopping on that set. (D1 encoder: `../encoders/`.)

## Code
`survpath_ext` options `single_branch`, `attn_heads`, `attn_blocks`; `inner_val_frac`,
`early_stopping` in `train_survival.py` ([#21](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/21), [#31](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/31), [#41](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/41)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/D3a.yaml --cohort <luad|kirc|ucec>
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```

## Checks
New switches default to R0's behaviour (R0 reproduced exactly after D4 was added). D6's IBS is not
computed (scored at 4-bin times).

## Result (see results.md)
Only D3a changes SurvPath detectably: removing the slide branch gives 0.637, +0.063 [0.003, 0.121]
over R0 (borderline: the interval's lower edge is 0.003; +0.020 over the SNN, not resolved). D2, D4, D5, D6 and early stopping: no effect
detected. Early stopping chose epochs 0-12 (median 4).

## Interpretation
The slide branch, not the attention design, the pathway set or the loss, is what holds SurvPath back.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
