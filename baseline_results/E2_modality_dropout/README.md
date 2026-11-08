# E2: modality dropout and the missing-modality test (S4)

## What and why
During training, drop the slide with probability p and the RNA with another p (never both),
replacing it with learned missing tokens (E2.1-E2.3: p = 0.1 / 0.2 / 0.3) or zeros (E2.4: p = 0.2).
Every `survpath_ext` run is also scored with the slide removed and with the RNA removed (S4).

## Code
`survext/models/survpath_ext.py`, `survext/train/train_survival.py` (S4 scoring), configs `E2.*.yaml`
([#24](https://github.com/IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline/pull/24)).
```bash
source scripts/narval/env.sh
# one GPU job per config and cohort (3 seeds x 5 folds; finished runs are skipped)
sbatch --account=rpp-uanazodo --time=04:00:00 --mem=64G slurm/gpu.sbatch \
  -m survext.train.run_batch --configs configs/ablations/E2.2.yaml --cohort <luad|kirc|ucec>
python -m survext.analysis.tables --out baseline_results/final           # tables
python -m survext.analysis.paired_bootstrap --out baseline_results/final # paired bootstrap
```

## Result (see results.md; S4 in `../final/s4_missing.csv`)
No E2 config beats R0 (all intervals include 0). With p >= 0.2 the model scored *without* its slide
reaches 0.632-0.636, the level of SurvPath's RNA branch alone, versus 0.55-0.57 with the slide.

## Interpretation
Dropout does not improve the full model; it shows the slide lowers the c-index when present.

## How to read the numbers
C-index (higher is better), 15 runs = 5 hospital-held-out folds x seeds 1-3, last epoch scored.
"95% CI (fold bootstrap)" is the interval of the config mean; differences between configs are the
**paired patient bootstrap** (same test patients for both models, 5,000 resamples), reported as
delta [95% CI]. About 160 comparisons were made in total, so a few intervals excluding 0 are expected
by chance. Full numbers: `results.md` in this folder (generated from `../final/`, not edited by hand).
