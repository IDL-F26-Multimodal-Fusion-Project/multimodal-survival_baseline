# E3: contrastive (InfoNCE) pretraining and data efficiency

## What and why
Objective 2 of the proposal. Before survival training, SurvPath's slide projection and pathway
networks are trained so that each patient's pooled slide embedding matches their RNA embedding
(symmetric InfoNCE, no labels). Pool: this fold's training patients (E3.2) or plus all KIRC and UCEC
patients (E3.1). Data efficiency: 25% / 50% of the training fold's labels (E3.5a/b without, E3.5c/d
with pretraining; the subset depends only on the fold). LUAD.

## Code
`survext/train/pretrain_infonce.py`, `survext/analysis/pool_slides.py`, configs `E3.*.yaml`
([#30](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/30)). Figure: `../final/figures/data_efficiency.png` ([#44](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/44)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/E3.1.yaml --cohort <luad|kirc|ucec>
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```
Pooled slide vectors first: `python -m survext.analysis.pool_slides --cohorts luad kirc ucec`.

## Result (see results.md)
Pretraining is learned (slide-to-RNA top-1 retrieval 0.55 for E3.1, chance 0.0007) but changes the
c-index by less than 0.01 at 100%, 50% and 25% labels; no difference resolved.

## Interpretation
No data-efficiency gain from pretraining in this setting.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
