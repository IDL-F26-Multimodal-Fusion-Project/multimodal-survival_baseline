# Exploratory findings (after the final stage)

> Evidence files: `baseline_results/exploratory/` (copies of the `exploratory/...` paths below).

Analyses run after the main experiments, the final tables and the paired bootstrap were complete.
They are kept apart from `Findings.md` so they do not change its results or conclusions. Each
started from a question raised by the main results; none was planned in advance, and none changes
the pre-specified final model F. Same rules as `Findings.md`: **Result** lines are measured numbers
from the files named; **Interpretation** lines are labelled.

## X1. Does disease-specific survival (DSS) change the gap to clinical Cox?

Question (after reading MMP, Song et al. ICML 2024, which uses DSS): under OS, age can predict deaths
from other causes; under DSS those deaths are censored. Is part of clinical Cox's lead age predicting
non-cancer deaths? Method: clinical Cox (as B1) with four variable sets, OS and DSS, on the same
patients (those with DSS recorded: LUAD 420 patients / 102 DSS deaths, KIRC 500 / 108, UCEC
501 / 54), hospital-held-out folds. `survext/analysis/clinical_parts.py` (branch
`simbiat/exploratory-dss`). Source: `exploratory/clinical_parts/clinical_parts_summary.csv`.

Result (c-index, OS / DSS):

| Variables | LUAD | KIRC | UCEC |
|---|---|---|---|
| stage | 0.629 / 0.645 | 0.685 / 0.800 | 0.718 / 0.775 |
| age | 0.482 / 0.542 | 0.574 / 0.524 | 0.587 / 0.510 |
| age + stage | 0.631 / 0.654 | 0.728 / 0.800 | 0.748 / 0.770 |
| age + stage + grade (B1's variables) | 0.631 / 0.654 | 0.719 / 0.825 | 0.768 / 0.813 |

Interpretation:
- Stage carries almost all of clinical Cox's signal under both endpoints; age alone is near chance
  (0.48-0.59) and adds at most 0.04 to stage.
- Under DSS clinical Cox becomes **stronger**, not weaker (KIRC 0.719 -> 0.825, UCEC 0.768 -> 0.813),
  because stage predicts cancer death even better than death from any cause.
- So the gap to clinical Cox is not explained by age predicting other-cause deaths, and switching to
  DSS is unlikely to let the deep models close it.
- These OS numbers are on the DSS subset, so they differ slightly from B1 on all patients (LUAD
  0.631 here vs 0.658).

## X2. Image branch: prototype slide summaries and a Cox loss with patient batches (simplified MMP)

Question (after reading MMP, Song et al. ICML 2024): MMP summarises each slide into a few
prototype tokens, which makes a Cox loss with batches of 64 patients practical (we train with the
4-bin NLL loss, batch 1). Does either help?
Method: per fold, a 16-cluster k-means codebook fit on tiles sampled from that fold's training
slides only; each slide = 16 tokens (mean UNI tile feature per cluster). Simplified vs MMP: hard
k-means instead of a Gaussian mixture, no mixture weights. Cox partial likelihood (Breslow) over
batches of 64 patients, score = the model's risk. Configs `configs/exploratory/X2.1-X2.4.yaml`;
`survext/analysis/prototypes.py`, Cox loss in `survext/train/train_survival.py` (branch
`simbiat/exploratory-dss`). 3 cohorts x 3 seeds x 5 hospital-held-out folds, same recipe otherwise.
These runs ran on CPU (single-process data loading); the main results ran on GPU. R0 was rerun on
GPU with the new code and is unchanged (identical metrics).
Source: `exploratory/x2/x2_comparisons.csv` (paired patient bootstrap, 5,000 resamples).

Result (c-index, 15 runs each):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| X2.1 SurvPath on prototypes, NLL | 0.551 | 0.598 | 0.567 |
| X2.2 SurvPath on prototypes, Cox loss batch 64 | 0.601 | 0.685 | 0.650 |
| X2.3 F on prototypes, Cox loss batch 64 | 0.624 | 0.732 | 0.716 |
| X2.4 ABMIL (slides only) on prototypes, Cox loss | 0.557 | 0.667 | 0.627 |
| Reference: R0 / F / B4 / B1 clinical Cox | 0.574 / 0.596 / 0.546 / 0.658 | 0.601 / 0.678 / 0.621 / 0.724 | 0.556 / 0.672 / 0.547 / 0.768 |

Paired differences (delta [95% CI]; * excludes 0; (b) an edge within 0.005 of 0):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| X2.1 vs R0 (prototypes alone) | -0.023 [-0.073, 0.027] | -0.003 [-0.051, 0.043] | +0.011 [-0.051, 0.074] |
| X2.2 vs X2.1 (Cox loss) | +0.051 [-0.001, 0.103] (b) | +0.088 [0.041, 0.134]* | +0.083 [0.020, 0.143]* |
| X2.2 vs R0 | +0.027 [-0.030, 0.081] | +0.084 [0.037, 0.136]* | +0.094 [0.019, 0.165]* |
| X2.4 vs B4 (image branch alone) | +0.011 [-0.043, 0.062] | +0.045 [0.006, 0.088]* | +0.080 [0.008, 0.147]* |
| X2.3 vs X2.2 (clinical late fusion) | +0.023 [0.002, 0.044]* (b) | +0.046 [0.016, 0.077]* | +0.066 [0.041, 0.094]* |
| X2.3 vs F | +0.029 [-0.017, 0.075] | +0.053 [0.016, 0.093]* | +0.044 [-0.026, 0.108] |
| X2.3 vs B1 clinical Cox | -0.034 [-0.089, 0.019] | +0.008 [-0.036, 0.056] | -0.051 [-0.115, 0.006] |

Interpretation:
- The gain comes from the Cox loss with patient batches, not from the prototypes themselves
  (prototypes alone: no change). Batching lets the loss compare patients directly, as the c-index
  does.
- It improves the image branch on its own (ABMIL on slides only: +0.045 KIRC, +0.080 UCEC), the
  first slide-side change in this project that does.
- F with prototypes and the Cox loss (X2.3) is the best deep model and the first that cannot be
  distinguished from clinical Cox within TCGA on any cohort (all three intervals include 0; above
  Cox on KIRC, below on LUAD and UCEC). It does not beat clinical Cox.
- Exploratory and post hoc: chosen after seeing the main results, run on CPU, and not yet tested on
  CPTAC (needs CPTAC prototypes from an all-TCGA codebook).


CPTAC (in progress). Method: one prototype codebook per cohort fit on all TCGA cohort slides; TCGA
and CPTAC slides encoded with it; models trained on all TCGA (CPU) and tested once on CPTAC; 3-seed
ensemble; paired patient bootstrap (5,000). Source: `exploratory/x2/x2_4_cptac.csv`.

| X2.4 ABMIL, slides only, prototypes + Cox loss | CPTAC-LUAD | CPTAC-CCRCC | CPTAC-UCEC |
|---|---|---|---|
| c-index (95% CI) | 0.508 (0.42-0.60) | 0.609 (0.50-0.72) | 0.519 (0.40-0.63) |
| vs B4 (ABMIL, UNI, NLL) | -0.014 [-0.113, 0.088] | -0.010 [-0.106, 0.088] | +0.030 [-0.079, 0.141] |
| vs B1 clinical Cox | -0.142 [-0.252, -0.029]* | -0.135 [-0.301, 0.034] | -0.168 [-0.316, -0.024]* |

Interpretation: the slide-only gain from the Cox loss within TCGA (KIRC, UCEC) does not carry over
to new hospitals: on CPTAC the slide-only model stays near chance and no better than the original
ABMIL.

Source for the rows below: `exploratory/x2/x2_cptac_and_nostage.csv`.

| CPTAC (3-seed ensemble) | CPTAC-LUAD | CPTAC-CCRCC | CPTAC-UCEC |
|---|---|---|---|
| X2.3 F on prototypes + Cox loss | 0.601 (0.52-0.67) | 0.735 (0.63-0.82) | 0.635 (0.53-0.73) |
| X2.3 vs B1 clinical Cox | -0.049 [-0.130, 0.032] | -0.010 [-0.129, 0.112] | -0.052 [-0.171, 0.066] |
| X2.3 vs F | +0.004 [-0.070, 0.075] | +0.022 [-0.071, 0.126] | +0.023 [-0.074, 0.118] |
| X2.3 vs R0 | +0.111 [0.039, 0.181]* | +0.138 [0.032, 0.243]* | +0.170 [0.060, 0.281]* |
| X2.2 SurvPath on prototypes + Cox loss | 0.569 (0.50-0.64) | 0.682 (0.56-0.78) | 0.598 (0.49-0.71) |
| X2.2 vs R0 | +0.079 [0.015, 0.142]* | +0.085 [-0.033, 0.197] | +0.133 [0.019, 0.243]* |

Interpretation (CPTAC): X2.3 performs like F on new hospitals (no difference resolved) and, like F,
cannot be distinguished from clinical Cox. Without clinical data, the Cox loss with prototypes
(X2.2) does improve SurvPath at new hospitals (LUAD, UCEC resolved), while the slide-only model
(X2.4) does not.

## X3. Without stage: does our method beat the clinical baseline? (in progress)

Question: MMP's clinical baseline (age, sex, grade) has no stage. Without stage, how strong is the
clinical baseline, and do our models beat it? Configs: B1ns = clinical Cox on age and grade (age only
on LUAD, which has no grade), `survext/baselines/cox.py --models B1ns`; F-ns = F with age and grade
only; X2.3-ns = X2.3 with age and grade only (`configs/exploratory/`).
Source: `baselines/survext/B1ns/<cohort>/seed1/fold*/metrics.json` (5 hospital-held-out folds).

Result so far (c-index):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| B1ns clinical Cox, no stage (age, grade) | 0.529 (age only) | 0.655 | 0.665 |
| B1 clinical Cox with stage | 0.658 | 0.724 | 0.768 |
| X2.3-ns F on prototypes + Cox loss, no stage (age, grade) | 0.612 | 0.712 | 0.671 |
| X2.3 (with stage) | 0.624 | 0.732 | 0.716 |
| F-ns F without stage (age, grade; NLL loss, all tiles) | 0.585 | 0.613 | 0.595 |
| F (with stage) | 0.596 | 0.678 | 0.672 |

Paired differences (source `exploratory/x2/x2_cptac_and_nostage.csv`):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| X2.3-ns vs B1ns (both without stage) | +0.083 [0.010, 0.157]* | +0.057 [0.017, 0.100]* | +0.006 [-0.064, 0.072] |
| X2.3-ns vs X2.3 (cost of removing stage) | -0.013 [-0.033, 0.007] | -0.020 [-0.042, 0.001] (b) | -0.045 [-0.069, -0.023]* |
| X2.3-ns vs B1 (clinical Cox with stage) | -0.047 [-0.110, 0.013] | -0.012 [-0.059, 0.039] | -0.097 [-0.160, -0.037]* |

F-ns against every baseline (paired bootstrap, 5,000; source `exploratory/x2/fns_vs_all.csv`):

| F-ns vs | LUAD | KIRC | UCEC |
|---|---|---|---|
| B1ns clinical Cox, no stage | +0.057 [-0.010, 0.125] | -0.041 [-0.087, 0.003] | -0.070 [-0.131, -0.010]* |
| F (cost of removing stage) | -0.010 [-0.043, 0.023] | -0.065 [-0.102, -0.029]* | -0.078 [-0.124, -0.036]* |
| X2.3-ns (same, prototypes + Cox loss) | -0.026 [-0.077, 0.025] | -0.099 [-0.134, -0.065]* | -0.076 [-0.136, -0.014]* |
| R0 SurvPath | +0.011 [-0.019, 0.041] | +0.012 [-0.033, 0.056] | +0.039 [-0.009, 0.087] |
| B3 SNN | -0.032 [-0.088, 0.030] | -0.044 [-0.096, 0.007] | +0.004 [-0.072, 0.081] |
| B1 clinical Cox with stage | -0.073 [-0.134, -0.013]* | -0.110 [-0.163, -0.059]* | -0.173 [-0.235, -0.110]* |

X2.3-ns against every baseline (paired bootstrap, 5,000; source `exploratory/x2/x23ns_vs_all.csv`):

| X2.3-ns vs | LUAD | KIRC | UCEC |
|---|---|---|---|
| B1ns clinical Cox, no stage | +0.083 [0.010, 0.156]* | +0.057 [0.017, 0.102]* | +0.006 [-0.066, 0.074] |
| R0 SurvPath | +0.038 [-0.017, 0.090] | +0.111 [0.061, 0.160]* | +0.115 [0.045, 0.182]* |
| B3 SNN | -0.005 [-0.061, 0.052] | +0.055 [0.008, 0.102]* | +0.081 [0.020, 0.143]* |
| B2h elastic-net Cox, Hallmark | -0.032 [-0.081, 0.017] | +0.053 [0.002, 0.105]* (b) | +0.020 [-0.052, 0.093] |
| B2 elastic-net Cox, full RNA | -0.026 [-0.073, 0.023] | +0.090 [0.040, 0.142]* | +0.033 [-0.031, 0.100] |
| B4 ABMIL | +0.066 [0.019, 0.114]* | +0.090 [0.053, 0.130]* | +0.124 [0.059, 0.188]* |
| F (with stage) | +0.016 [-0.030, 0.062] | +0.033 [-0.005, 0.073] | -0.002 [-0.071, 0.064] |
| B1 clinical Cox with stage | -0.047 [-0.108, 0.014] | -0.012 [-0.059, 0.038] | -0.097 [-0.160, -0.038]* |

Interpretation: without stage, clinical Cox loses 0.07-0.13 (on LUAD, age alone gives 0.529, close
to MMP's reported LUAD clinical baseline of 0.528), and our model beats it on LUAD and KIRC. Removing
stage costs our model much less (0.01-0.02 on LUAD and KIRC, 0.045 on UCEC): RNA and slides recover
much of what stage provides, except on UCEC. Without stage, our model is never clearly worse than
any baseline that also lacks stage; it is clearly better than all of them on KIRC, than SurvPath,
the SNN and ABMIL on UCEC, and than the no-stage clinical model and ABMIL on LUAD, where it is level
with the RNA models. It does not beat clinical Cox with stage. So "deep model beats the clinical
baseline" holds only when the baseline lacks stage, which reconciles our results with published
claims (MMP's LUAD clinical baseline 0.528 vs our age-only 0.529). The no-stage comparison was added
after the main results.

The pre-specified F does not show this. Without stage, F (trained with the NLL loss) loses 0.065 /
0.078 on KIRC / UCEC, is level with the no-stage clinical model on LUAD and KIRC and below it on UCEC
(-0.070, excluding 0), and is not distinguishable from SurvPath. The no-stage advantage, and the small
cost of removing stage, appear only with the Cox loss (X2.3-ns vs F-ns: -0.026 / -0.099* / -0.076*).
So the no-stage result is a property of the Cox-loss model (exploratory), not of F.

