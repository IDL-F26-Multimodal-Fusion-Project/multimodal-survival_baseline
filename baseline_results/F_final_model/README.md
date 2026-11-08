# F: the final model (SurvPath + clinical late fusion)

## What and why
Chosen by `survext/analysis/select_f.py` with a rule fixed before the LUAD ablations finished: per
block, the best config joins F if it beats R0 on LUAD on average and in at least 3 of 5 folds; if the
block's best fails, the block adds nothing. Only E1.2 qualified: **F = R0 + clinical late fusion**.
The selection log is the header of `configs/ablations/F.yaml`. F was then run unchanged on KIRC,
UCEC (confirmation) and CPTAC.

## Code
`survext/analysis/select_f.py`, `configs/ablations/F.yaml`, `S1_F.yaml` ([#35](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/35), [#45](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/45)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/F.yaml --cohort <luad|kirc|ucec>
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```
`python -m survext.eval.external --tcga <cohort> --configs configs/ablations/F.yaml` (CPTAC).

## Checks
F's LUAD runs (newer commit) are identical to E1.2's in all 15 runs.

## Result (see results.md)
- CV: 0.596 (LUAD, optimistic: chosen there) / 0.678 / 0.672. Versus R0: +0.078 [0.025, 0.127] KIRC,
  +0.117 [0.061, 0.171] UCEC. Versus clinical Cox: -0.063 / -0.045 / -0.095, all excluding 0.
- CPTAC: 0.597 / 0.713 / 0.612; above R0 on LUAD and UCEC (intervals exclude 0), not distinguishable
  from clinical Cox on any cohort.
- Removing the slide at test raises F's c-index on all three cohorts.

## Interpretation
F fixes SurvPath on new hospitals and cohorts not used to choose it, but does not beat a staging-based
Cox model within TCGA. Variants: stain-normalised F (`../A4_stain_norm/`), F on CTransPath
(`../encoders/`, exploratory).

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
