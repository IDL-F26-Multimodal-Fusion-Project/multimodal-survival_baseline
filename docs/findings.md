# Findings: multimodal survival on TCGA LUAD, KIRC, UCEC

Living results log, updated as runs finish. Last update: **2026-11-08 16:25 EST**. Audited
against the result files at that time (section 15 lists where each number comes from).

> **Repository copy.** Paths in section 15 under `/scratch/joyinola/indl_project/` are on Narval.
> The committed copies are in `baseline_results/`: `final/` (all tables, the 5,000-resample paired
> bootstrap, figures) and one folder per experiment block, each with a README and a generated
> `results.md`.

Rules for this file:
- **Result** lines are measured numbers, taken from the files in section 15 (produced by
  `survext.analysis.tables`, `figures`, `select_f`, `site_probe` and `survext.eval.external`).
- **Interpretation** lines are our reading of the results, labelled as such.
- Anything not finished is marked *pending*.

## 0. Setup and how to read the numbers

- **Cohorts** (patients with slides, RNA and overall survival; deaths): TCGA LUAD 452 (161),
  KIRC 508 (169), UCEC 501 (81). Months = days / 30.
- **Inputs:** frozen UNI tile features (1,024 values per 256x256 tile at 20x); RNA as 4,241
  Hallmark genes (50 pathway tokens for SurvPath; one vector for the SNN); clinical age, stage,
  grade (TCGA-LUAD has no grade).
- **Evaluation:** 5 hospital-held-out folds (whole hospitals per test fold) x seeds 1, 2, 3 = 15
  runs per config and cohort. Nothing is chosen on a test fold.
- **Deep-model recipe:** RAdam lr 5e-4, weight decay 1e-3, cosine schedule, 20 epochs, last epoch
  scored, 4,096 random patches per patient per epoch, 4 time bins from the training fold only.
- **Metrics:** Harrell's c-index (primary), IPCW c-index, integrated Brier score (IBS, lower is
  better). "CI" = 95% fold-bootstrap interval of the config mean. "Delta" = mean of the 5
  per-fold differences vs the reference config; "won" = folds in which it is higher.
- **Paired patient bootstrap (section 16):** for every comparison, test patients are resampled
  1,000 times within each fold (the same draw for both models and all seeds) and the c-index
  difference is averaged over folds and seeds; on CPTAC the 3-seed ensembles are compared on
  resampled CPTAC patients. Reported as delta [95% CI]. This replaces "folds won" as the main
  evidence for a difference. It treats the test folds as fixed (it does not capture variation
  from other hospital splits). Final run: 5,000 resamples; interval edges vary by about 0.005
  between bootstrap runs, so an interval with an edge within 0.005 of 0 is marked **(b)**
  (borderline) and is not treated as resolved either way. About 160 comparisons are tested, so a few intervals excluding 0
  are expected by chance; consistent patterns carry more weight than single intervals.
- **Cox models** (B1, B2, B2h) are deterministic: one run per fold, compared on fold means.

## 1. Protocol checks

| Check | Result |
|---|---|
| survext R0 vs the earlier main.py SurvPath on LUAD | seed 1: 0.572 vs 0.572 +- 0.058 |
| `survpath_ext` with every switch off vs R0 | identical c-index, IPCW and IBS (LUAD fold 0, seed 1, 1 epoch) |
| R0 re-run after the A1-A3 and E3 code was added | identical to the line above |
| UNI weights downloaded with Simbiat's access vs the shared TCGA features | re-embedding slide TCGA-55-8207 gives an identical tensor (92 x 1,024, max difference 0.0) |
| CTransPath weights (downloaded, not gated) vs the CTransPath features of our SurvPath reproduction | re-embedding slide TCGA-A7-A6VX (BRCA, 23 tiles) gives an identical tensor (23 x 768, max difference 0.0) |
| CPTAC RNA vs TCGA RNA, same transform | per-gene mean correlation 0.960 / 0.964 / 0.934 (LUAD / CCRCC / UCEC); mean shift 0.08 / 0.12 / 0.35 log2 units |
| F (run later, at a newer commit) vs E1.2 on LUAD, same seeds and folds | identical c-index in all 15 runs (mean 0.596 both): results reproduce across code versions |
| Unit tests | 33 pass (CPU; synthetic data and the real LUAD files) |

**S2, bin-edge leakage (LUAD).** Result: bins from all patients (old main.py behaviour) 0.555
vs training-fold bins (R0) 0.574; delta -0.019; R0 higher in 3 of 5 folds.
Interpretation: the leak in the old code did not inflate the old results.

**S3, where the spread comes from** (sd of the c-index). Result:

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| R0: between folds / between seeds within a fold | 0.040 / 0.045 | 0.087 / 0.048 | 0.068 / 0.049 |
| B3 SNN | 0.027 / 0.017 | 0.036 / 0.011 | 0.097 / 0.017 |
| B4 ABMIL | 0.063 / 0.036 | 0.070 / 0.028 | 0.059 / 0.051 |

Interpretation: the slide models' seed-to-seed spread (0.028-0.051) is 2-4 times the SNN's
(0.011-0.017); single-seed comparisons of slide models would be unreliable.

## 2. Baselines (hospital-held-out CV)

Result (c-index, mean [95% fold-bootstrap CI]):

| Config | Model | LUAD | KIRC | UCEC |
|---|---|---|---|---|
| B1 | Clinical Cox (age, stage, grade) | 0.658 [0.62-0.68] | 0.724 [0.67-0.77] | 0.768 [0.75-0.79] |
| B2 | Elastic-net Cox, all protein-coding genes (19,470-19,515 after dropping constant genes) | 0.638 [0.62-0.65] | 0.622 [0.60-0.65] | 0.638 [0.61-0.67] |
| B2h | Elastic-net Cox, 4,241 Hallmark genes | 0.644 [0.61-0.68] | 0.659 [0.64-0.68] | 0.651 [0.63-0.68] |
| B3 | SNN on RNA | 0.617 [0.60-0.64] | 0.657 [0.62-0.68] | 0.590 [0.51-0.66] |
| B4 | ABMIL on slides (UNI) | 0.546 [0.50-0.60] | 0.621 [0.57-0.68] | 0.547 [0.51-0.60] |
| B5 | ABMIL on slides (ResNet-50) | 0.542 [0.49-0.61] | - | - |
| B5c | ABMIL on slides (CTransPath, the SurvPath paper's encoder) | 0.541 | 0.635 | 0.575 |
| B6 = R0 | SurvPath (slides + RNA) | 0.574 [0.55-0.61] | 0.601 [0.53-0.67] | 0.556 [0.50-0.61] |

LUAD IPCW c-index / IBS: B1 0.601 / 0.143; B2 0.615 / 0.150; B3 0.539 / 0.238; B4 0.515 /
0.257; R0 0.555 / 0.268. (Cox IBS uses each model's continuous survival curve; deep models use
their 4-bin curve, so IBS is not strictly like-for-like across the two families.)

Results:
1. B1 is above every deep model on every cohort; the smallest gap is LUAD vs B3 (+0.041), the
   largest UCEC vs R0 (+0.212).
2. B2h is at or above B3 on all three cohorts (+0.027 / +0.002 / +0.061). B2 is above B3 on LUAD
   and UCEC and below it on KIRC (0.622 vs 0.657).
3. R0 is below B3 on all three cohorts (-0.043 / -0.056 / -0.034) and not consistently above B4
   (+0.028 / -0.020 / +0.009).
4. B5 vs B4 on LUAD: 0.542 vs 0.546 (delta -0.004, 2 of 5 folds).

Interpretation: in these cohorts, under hospital-held-out evaluation, clinical variables carry
more prognostic signal than either RNA or slides, and fusion as SurvPath does it adds nothing
over RNA alone.

## 3. Why SurvPath does not beat RNA alone

Results:

| Evidence | Result |
|---|---|
| Training loss, first -> last epoch, mean over 15 runs | SNN 1.20 -> 0.48 (LUAD), 1.17 -> 0.63 (KIRC), 1.15 -> 0.06 (UCEC); ABMIL (UNI) ~1.1 -> 0.002-0.012; R0 (UNI) ~1.1 -> 0.008-0.047 |
| Training loss with CTransPath instead of UNI (ABMIL, final epoch) | CTransPath 0.378 / 0.350 / 0.091 vs UNI 0.007 / 0.012 / 0.002 (LUAD / KIRC / UCEC); test c-index 0.541 / 0.635 / 0.575 vs 0.546 / 0.621 / 0.547 |
| Training loss with ResNet-50 instead of UNI (LUAD) | ABMIL: UNI 1.12 -> 0.007 vs ResNet-50 1.19 -> 0.963; SurvPath: UNI 1.11 -> 0.025 vs ResNet-50 1.10 -> 0.949. Test c-index the same: ABMIL 0.546 vs 0.542, SurvPath 0.574 vs 0.569 |
| Late fusion of saved predictions (mean of SNN and ABMIL risk ranks) | 0.605 / 0.664 / 0.595 vs SNN 0.617 / 0.657 / 0.590 (difference -0.012 / +0.007 / +0.005) |
| B7: SurvPath (main.py, LUAD, 3 seeds) with the released RNA bug (each patient gets another patient's RNA) | misaligned 0.561 / 0.528 / 0.585 (mean 0.558) vs aligned 0.572 / 0.543 / 0.565 (mean 0.560) |
| D3a: SurvPath with the slide always removed | 0.637 [0.61-0.66]; vs B3 +0.020 (4 of 5 folds); vs R0 +0.063 |
| D3b: SurvPath with the RNA always removed | 0.570; vs B4 +0.024 (4 of 5 folds); vs R0 -0.004 |
| S4: E2 models scored with the slide removed at test time | E2.2-E2.4: 0.632-0.636 vs 0.551-0.566 with the slide; E2.1: 0.583 vs 0.566 |
| S6: balanced accuracy of predicting the hospital (5-fold CV, logistic regression) | pooled UNI slide 0.846 / 0.901 / 0.836; pooled ResNet-50 slide 0.696 (LUAD); Hallmark RNA 0.149 / 0.375 / 0.237; chance 0.067 / 0.100 / 0.071 |

Interpretation:
- With UNI features, every model with a slide branch drives the training loss to near zero.
  With ResNet-50 features the same models do not (loss stays ~0.95), yet their test c-index is
  unchanged. So memorising the training set is encoder-dependent and is **not** what limits
  test performance: the slide models do equally badly with or without it.
- SurvPath with ResNet-50 slides (D1, 0.569, no memorisation) is still below SurvPath's RNA
  branch alone (D3a, 0.637): adding slides lowers the c-index whether or not the model
  memorises.
- B7: scrambling the RNA leaves SurvPath's c-index unchanged on LUAD, so SurvPath is not using
  the RNA here. D3a: the same architecture with the slide removed scores 0.063 higher. Together:
  the slide branch, not the pathway encoder, is what holds SurvPath back, with UNI or ResNet-50.
- CTransPath (the paper's encoder) behaves like ResNet-50 for ABMIL: much less memorisation
  than UNI, about the same test c-index (-0.005 / +0.013 / +0.028 vs UNI). Section 8b has
  SurvPath and F on CTransPath.
- S6: the slide features carry strong hospital signal (far above chance and far above RNA),
  which does not transfer to held-out hospitals.
- On the SurvPath paper: its RNA baselines were weaker than ours (its SNN averaged 0.550 over
  its five cohorts; our rerun 0.551), and its released code gives SurvPath misaligned RNA.
  B7 shows that on LUAD SurvPath scores the same either way. We did not re-run the paper's
  cohorts with misaligned vs aligned RNA, so for those cohorts this remains a likely
  explanation, not a tested one.

## 4. E1: clinical data in SurvPath (LUAD)

Result:

| Config | What | C-index | Delta (ref) | Won |
|---|---|---|---|---|
| E1.1 | Clinical tokens inside the attention | 0.553 | -0.021 (R0) | 2/5 |
| E1.2 | Clinical late fusion (joined at the risk head) | 0.596 [0.57-0.63] | +0.022 (R0) | 4/5 |
| E1.3 | E1.1 + clinical masking p = 0.3 | 0.564 | -0.010 (R0) | 2/5 |
| E1.4a | E1.1 without age | 0.578 | +0.004 (R0) | 4/5 |
| E1.4b | E1.1 without stage | 0.547 | -0.027 (R0) | 1/5 |
| E1.5 | E1.1 with clinical values shuffled across patients (control) | 0.548 | -0.006 (E1.1) | 2/5 |
| E1.4c | E1.1 without grade | not run on LUAD (no grade in TCGA-LUAD) | | |

Interpretation: clinical data helps SurvPath only through late fusion. Removing stage gives
the lowest E1 score. E1.2 (0.596) remains below clinical Cox (0.658).

## 5. E2: modality dropout (LUAD)

Result:

| Config | What | C-index | Delta vs R0 | Won | Slide removed at test | RNA removed at test |
|---|---|---|---|---|---|---|
| E2.1 | p = 0.1, learned missing tokens | 0.566 | -0.008 | 3/5 | 0.583 | 0.560 |
| E2.2 | p = 0.2 | 0.552 | -0.022 | 1/5 | 0.632 | 0.554 |
| E2.3 | p = 0.3 | 0.551 | -0.023 | 1/5 | 0.636 | 0.565 |
| E2.4 | p = 0.2, zeros instead of learned tokens | 0.566 | -0.008 | 2/5 | 0.634 | 0.560 |

Interpretation: modality dropout does not improve the full model. With p >= 0.2, the model
scored without its slide reaches the level of the RNA-only branch (D3a 0.637).

## 6. E3: contrastive (InfoNCE) pretraining and data efficiency (LUAD)

Pretraining aligns each patient's pooled slide embedding with their RNA embedding, without
survival labels, on every training-fold patient (E3.2: this cohort only, 329-400 patients per
fold; E3.1 and E3.5c/d: plus all KIRC and UCEC patients, 1,338-1,409).
Result, pretraining itself: top-1 retrieval of a patient's RNA from their slide, mean over runs:
E3.1 0.552 (range 0.50-0.59; chance 0.0007); E3.2 0.818 (0.70-0.94; chance 0.003).

Result, survival (c-index):

| Labelled training patients | Without pretraining | With pretraining |
|---|---|---|
| 100% | R0 0.574 | E3.1 0.573 (delta -0.001, 3/5) / E3.2 0.568 (-0.006, 4/5) |
| 50% | E3.5b 0.529 | E3.5d 0.532 (+0.004 vs E3.5b, 2/5) |
| 25% | E3.5a 0.551 | E3.5c 0.557 (+0.005 vs E3.5a, 2/5) |

Interpretation: the pretraining objective is learned, but it does not improve survival
prediction at any label budget (all differences under 0.01, smaller than the seed spread in
section 1). A possible reason, not tested: what the slide and RNA embeddings learn to share is
limited if the slide features mostly encode hospital (section 3). The 25% row scoring above
the 50% row is within that noise.

## 7. A: augmentations and RNA scaling (LUAD)

Result:

| Config | What | C-index | Delta vs R0 | Won |
|---|---|---|---|---|
| A1.1 | 1,024 instead of 4,096 patches per epoch | 0.548 | -0.026 | 1/5 |
| A1.2 | Patch masking p = 0.25 | 0.558 | -0.016 | 1/5 |
| A1.3 | Feature noise, 0.1 sd | 0.563 | -0.011 | 3/5 |
| A1.4 | Slide drop p = 0.5 | 0.576 | +0.002 | 3/5 |
| A1.5 | Feature dropout p = 0.1 | 0.561 | -0.013 | 2/5 |
| A2.1 | Pathway masking p = 0.1 | 0.557 | -0.017 | 3/5 |
| A2.2 | Gene dropout p = 0.1 | 0.561 | -0.013 | 1/5 |
| A2.3 | RNA noise, sd 0.05 | 0.549 | -0.025 | 1/5 |
| A2.4 | Rank-scaled RNA (scaling change, not augmentation) | 0.571 | -0.003 | 3/5 |
| A2.5 | Per-gene z-scored RNA (scaling change) | 0.585 | +0.011 | 2/5 |
| A3.1 | Within-bin mixup p = 0.5 | 0.561 | -0.013 | 1/5 |
| A4 | Macenko stain normalisation before UNI | *pending* (section 12) | | |

Interpretation: no augmentation improves on R0 by more than 0.002; the largest gain is a
scaling change (A2.5, +0.011, 2 of 5 folds). None meets the F rule.

## 8. D: design ablations (LUAD)

Result:

| Config | What | C-index | Delta | Won |
|---|---|---|---|---|
| D1 | SurvPath on ResNet-50 instead of UNI | 0.569 [0.51-0.60] | -0.004 vs R0 | 3/5 |
| D3a | RNA branch only | 0.637 | +0.020 vs B3 | 4/5 |
| D3b | Slide branch only | 0.570 | +0.024 vs B4 | 4/5 |
| D5a | Loss alpha 0 (R0 uses 0.5) | 0.548 | -0.026 vs R0 | 1/5 |
| D5b | Loss alpha 0.9 | 0.577 | +0.003 vs R0 | 4/5 |
| D6 | 8 time bins (IBS not computed: scored at 4-bin times) | 0.564 | -0.010 vs R0 | 2/5 |
| D_IV | R0 trained without about 20% of its hospitals (held out as inner validation) | 0.550 | -0.024 vs R0 | 1/5 |
| D_ES | D_IV + early stopping on that inner validation set | 0.554 | +0.005 vs D_IV | 2/5 |

D_ES detail: epochs chosen 0-12 (median 4) over the 15 runs. D_IV mean inner-validation c-index by epoch (all 20 epochs in
`baseline_results/final/training_curves.csv`): 0.519 at epoch 0, 0.552 at epoch 2, a peak of 0.558 at
epoch 7, then 0.528 at epoch 19.
Interpretation: the inner-validation c-index peaks around epochs 2-7 and never exceeds 0.56 on
average; stopping there does not give a better model on the test hospitals.
| D4a | 2 attention heads (same total width) | 0.569 [0.55-0.59] | -0.005 vs R0 | 4/5 |
| D4b | 2 attention blocks | 0.588 [0.56-0.61] | +0.014 vs R0 | 3/5 |

Interpretation (D4): more heads or a second attention block change the c-index by at most
0.014, within seed noise; the attention capacity is not what limits SurvPath here.
| D2 | 331 "combine" pathways (281 Reactome + 50 Hallmark) instead of 50 Hallmark | 0.546 [0.53-0.57] | -0.028 vs R0 | 1/5 |

Interpretation (D2): the larger pathway set does not help; it is lower than R0 in 4 of 5 folds.

## 8b. CTransPath encoder (exploratory: added after F was chosen)

Same recipe, folds and seeds; CTransPath features (768-d) for every TCGA cohort slide; the
weights reproduce our earlier CTransPath features exactly (section 1). Result (c-index, 15 runs;
paired bootstrap delta [95% CI]):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| B5c ABMIL, CTransPath vs B4 (UNI) | 0.541 vs 0.546 | 0.635 vs 0.621 | 0.575 vs 0.547 |
| D1c SurvPath, CTransPath vs R0 (UNI) | 0.537 vs 0.574, -0.037 [-0.083, 0.010] | 0.618 vs 0.601, +0.017 [-0.034, 0.067] | 0.604 vs 0.556, +0.048 [-0.018, 0.109] |
| Fc F, CTransPath vs F (UNI) | 0.613 vs 0.596, +0.017 [-0.022, 0.056] | 0.706 vs 0.678, +0.028 [0.001, 0.056]* (b) | 0.709 vs 0.672, +0.037 [-0.003, 0.077] |
| Fc vs B1 clinical Cox | -0.046 [-0.091, 0.000] (b) | -0.017 [-0.047, 0.013] | -0.058 [-0.103, -0.015]* |
| Fc vs B3 SNN | -0.004 [-0.064, 0.056] | +0.049 [-0.008, 0.106] | +0.119 [0.045, 0.194]* |
| Fc vs R0 | +0.039 [-0.010, 0.087] | +0.105 [0.047, 0.161]* | +0.153 [0.088, 0.221]* |
| Fc with the slide removed at test | 0.644 | 0.712 | 0.702 |
| Final training loss, CTransPath vs UNI (SurvPath / F) | 0.372 / 0.292 vs 0.025 / 0.026 | 0.307 / 0.208 vs 0.047 / 0.032 | 0.053 / 0.035 vs 0.008 / 0.006 |

Interpretation:
- CTransPath memorises far less than UNI in every model (as ResNet-50 does), but SurvPath and
  ABMIL score about the same as with UNI (no difference resolved).
- F on CTransPath (Fc) is the best deep model on all three cohorts. Its gap to clinical Cox is
  not resolved on LUAD (borderline) and KIRC, and remains on UCEC (-0.058).
- On UCEC, Fc is the first model whose c-index is not raised by removing the slide (0.709 with,
  0.702 without); on LUAD removing the slide still helps (0.644 vs 0.613).
- Because CTransPath was tested after F was chosen, Fc is exploratory; F (UNI) remains the
  pre-specified final model.

Result, CPTAC (CTransPath features for TCGA and CPTAC; 3-seed ensembles; bootstrap 95% CI;
paired bootstrap for differences):

| | CPTAC-LUAD | CPTAC-CCRCC | CPTAC-UCEC |
|---|---|---|---|
| Fc (F, CTransPath) | 0.602 (0.52-0.68) | 0.764 (0.67-0.86) | 0.668 (0.57-0.75) |
| Fc vs B1 clinical Cox | -0.047 [-0.108, 0.010] | +0.019 [-0.034, 0.079] | -0.019 [-0.094, 0.057] |
| Fc vs F (UNI) | +0.005 [-0.085, 0.099] | +0.051 [-0.005, 0.110] (b) | +0.056 [-0.011, 0.120] |
| Fc vs R0 | +0.112 [0.020, 0.212]* | +0.167 [0.036, 0.292]* | +0.203 [0.071, 0.337]* |
| D1c (SurvPath, CTransPath) | 0.524 (0.44-0.61) | 0.617 (0.49-0.72) | 0.524 (0.41-0.64) |
| D1c vs R0 | +0.034 [-0.038, 0.106] | +0.020 [-0.118, 0.152] | +0.059 [-0.028, 0.148] |
| B5c (ABMIL, CTransPath) | 0.477 (0.39-0.56) | 0.587 (0.48-0.69) | 0.553 (0.46-0.66) |
| B5c vs B4 | -0.044 [-0.148, 0.057] | -0.033 [-0.141, 0.078] | +0.064 [-0.049, 0.178] |

Interpretation: on new hospitals, Fc cannot be distinguished from clinical Cox on any CPTAC
cohort (point estimate above Cox on CCRCC, 0.764 vs 0.741) and is clearly above SurvPath on all
three. The slide-only and SurvPath models on CTransPath stay near chance on CPTAC-LUAD and UCEC,
as with UNI: the encoder change helps the model that also has clinical data and RNA, not the
slide branch alone.

## 9. S1: hospital-held-out vs random folds

Result (random vs hospital-held-out c-index):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| R0 | 0.548 vs 0.574 | 0.626 vs 0.601 | 0.564 vs 0.556 |
| B4 | 0.560 vs 0.546 | 0.661 vs 0.621 | 0.597 vs 0.547 |
| B3 | 0.573 vs 0.617 | 0.699 vs 0.657 | 0.576 vs 0.590 |
| B1 clinical Cox | 0.667 vs 0.658 | 0.752 vs 0.724 | 0.763 vs 0.768 |
| B2 elastic-net Cox, full RNA | 0.653 vs 0.638 | 0.702 vs 0.622 | 0.646 vs 0.638 |
| B2h elastic-net Cox, Hallmark | 0.617 vs 0.644 | 0.707 vs 0.659 | 0.672 vs 0.651 |
| F (LUAD: vs E1.2, the same configuration) | 0.615 vs 0.596 | 0.726 vs 0.678 | 0.692 vs 0.672 |

Interpretation: on KIRC every model scores higher on random folds, including clinical Cox
(+0.028) and elastic-net Cox (+0.048 to +0.080), so the KIRC gap reflects how patients fall into
folds (two hospitals hold 48% of KIRC patients), not slide-specific hospital signal. On UCEC the
slides-only model gains the most (+0.049 vs -0.004 to +0.020 for the Cox models), which is
consistent with S6; on LUAD all differences are under 0.03 except B3 (-0.044). The random and
hospital-held-out test sets differ, so these are not paired comparisons of the same patients.

## 10. S5: calibration

Method: predicted survival at 12 / 24 / 36 months vs Kaplan-Meier survival, by tertile of
predicted risk, pooled over test folds, per seed. Result, mean absolute gap:

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| R0 | 0.206 | 0.144 | 0.081 |
| B4 | 0.179 | 0.105 | 0.076 |
| B3 | 0.132 | 0.086 | 0.065 |
| E1.2 | 0.188 | - | - |

Result, high-risk tertile, predicted vs observed survival at 24 / 36 months: R0 LUAD 0.29 vs
0.69 / 0.17 vs 0.54; R0 KIRC 0.57 vs 0.77 / 0.40 vs 0.70; E1.2 LUAD 0.25 vs 0.64 / 0.20 vs
0.51; B4 LUAD 0.55 vs 0.70 / 0.44 vs 0.55; B3 LUAD 0.58 vs 0.62 / 0.30 vs 0.50; on UCEC the
high-risk tertile is within 0.08 for every model at every time.
Interpretation: the models predict too low survival for their high-risk patients, most for R0
and E1.2 on LUAD; the SNN is the best calibrated on all three cohorts.

## 11. Final model F

Rule (fixed before the LUAD ablations finished; `survext/analysis/select_f.py`): in each block,
the best config joins F only if its LUAD delta vs R0 is > 0 and it wins at least 3 of 5 folds;
if the block's best fails, the block adds nothing. Result:

| Block | Best config | Delta / won | Joins F |
|---|---|---|---|
| E1 clinical | E1.2 | +0.022 / 4 of 5 | yes |
| E2 modality dropout | E2.4 | -0.008 / 2 of 5 | no |
| E3 pretraining | E3.1 | -0.001 / 3 of 5 | no |
| Augmentation | A2.5 | +0.011 / 2 of 5 | no |
| Training | D_ES | +0.005 / 2 of 5 | no |

**F = R0 + E1.2 (clinical late fusion).** F on LUAD is the same configuration as E1.2 (identical
runs, section 1) and was chosen on LUAD, so its LUAD number (0.596, E1.2) is optimistic.

Result, confirmation on cohorts not used for the choice (15 runs each):

| | KIRC | UCEC |
|---|---|---|
| F | 0.678 [0.64-0.71] | 0.672 [0.64-0.71] |
| vs R0 | +0.078, 5 of 5 folds | +0.117, 5 of 5 folds |
| vs B3 SNN (0.657 / 0.590) | +0.021 | +0.082 |
| vs B1 clinical Cox (0.724 / 0.768) | -0.046 | -0.096 |
| IPCW c-index / IBS | 0.658 / 0.221 | 0.573 / 0.146 |
| S4: F with the slide removed at test / with the RNA removed | 0.711 / 0.676 | 0.716 / 0.691 |

On LUAD (15 runs, identical to E1.2): 0.596 with the slide, 0.638 with the slide removed, 0.572 with the RNA removed.
Interpretation: adding clinical data at the head improves SurvPath on both held-out cohorts in
every fold, more than on LUAD where it was chosen. F is still below clinical Cox alone. As
for R0, removing the slide raises F's c-index on all three cohorts.

## 12. A4: stain normalisation

Method: per-slide Macenko normalisation to the standard reference stain before UNI, on the
same tiles as the original features (fit on 64 tissue tiles per slide). Visual check on 2 TCGA
and 2 CPTAC slides: both map to the same reference H&E colours; black anthracotic pigment
becomes purple (the method models only H and E). All 1,588 TCGA cohort slides re-embedded;
CPTAC 1,571 of 1,583 so far.

Result, S6 on the normalised features (balanced accuracy of predicting the hospital; same
probe and folds as section 3; the original-UNI numbers reproduce section 3 exactly):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| UNI, original | 0.846 | 0.901 | 0.836 |
| UNI, Macenko-normalised | 0.739 | 0.854 | 0.790 |
| Chance | 0.067 | 0.100 | 0.071 |

Interpretation: stain normalisation removes part of the hospital signal (-0.05 to -0.11) but
the slide features still identify the hospital far above chance. Stain colour is one source of
the hospital signal, not the only one.
Result, survival on the normalised features (15 runs each; vs the same model on the original
features):

| | LUAD | KIRC | UCEC |
|---|---|---|---|
| A4.1 = R0 on normalised features | 0.510 vs 0.574 (-0.063, 0/5) | 0.617 vs 0.601 (+0.016, 3/5) | 0.561 vs 0.556 (+0.005, 2/5) |
| A4.2 = F on normalised features | 0.579 vs 0.596 (-0.017, 2/5) | 0.684 vs 0.678 (+0.006, 3/5) | 0.651 vs 0.672 (-0.021, 1/5) |
| A4.2 vs A4.1 (clinical late fusion, on normalised features) | +0.068 (5/5) | +0.067 (5/5) | +0.090 (5/5) |
| A4.2 with the slide removed at test / with the RNA removed | 0.641 / 0.567 | 0.720 / 0.669 | 0.729 / 0.640 |


Checks behind the LUAD drop: no slide failed the stain fit in any cohort (no mix of normalised
and raw features); the normalised features have the same tiles as the originals (60 of 60
slides checked per cohort); and they differ from the originals by a similar amount in every
cohort (mean cosine similarity 0.75 LUAD, 0.75 KIRC, 0.79 UCEC). No pipeline error was found.

Interpretation: stain normalisation does not improve SurvPath or F on any cohort within TCGA
(changes -0.021 to +0.016 except SurvPath on LUAD); on LUAD it lowers SurvPath to chance (0.510,
all 5 folds lower) and lowers F less (-0.017), presumably because F's clinical branch carries it.
Two earlier findings hold on the normalised features as well: clinical late fusion adds
+0.067 to +0.090 (all 15 folds), and removing the slide at test raises the c-index on every
cohort. A possible, untested reason for the
LUAD-only drop: the QC strips show Macenko maps black anthracotic (carbon) pigment, common in
lung tissue, to a purple close to haematoxylin-stained nuclei.
Result, CPTAC (trained on all TCGA, normalised features for both TCGA and CPTAC; same patients
as the unnormalised tests: 205 / 199 / 227; 3-seed ensemble, bootstrap 95% CI):

| | CPTAC-LUAD | CPTAC-CCRCC | CPTAC-UCEC |
|---|---|---|---|
| A4.1 = R0 on normalised features | 0.513 (0.42-0.61) | 0.671 (0.56-0.77) | 0.616 (0.51-0.73) |
| R0 on original features | 0.490 (0.40-0.57) | 0.597 (0.47-0.71) | 0.465 (0.36-0.59) |
| Change | +0.023 | +0.074 | +0.151 |
| A4.2 = F on normalised features | 0.596 (0.51-0.67) | 0.733 (0.64-0.83) | 0.642 (0.54-0.73) |
| F on original features | 0.597 (0.50-0.69) | 0.713 (0.60-0.82) | 0.612 (0.52-0.70) |
| Change | -0.001 | +0.020 | +0.030 |

Interpretation: on the external cohort stain normalisation raises SurvPath in all three cohorts,
most on UCEC (from 0.465, below chance, to 0.616) and CCRCC, and changes F by -0.001 to +0.030.
This is the opposite of its effect within TCGA (section 12, no gain), which fits the idea that
normalisation helps most where the stain differs most from the training hospitals. The
intervals overlap; whether these differences are larger than chance is tested by the paired
patient bootstrap (same CPTAC patients for both versions) at the final stage.

## 13. External test: TCGA -> CPTAC

Each model is trained once on every TCGA patient (same recipe) and tested on the matching CPTAC
cohort (hospitals not in TCGA): LUAD 205 patients / 55 deaths; CCRCC (tested with the KIRC
model) 200 / 32; UCEC 227 / 34. Result, c-index (bootstrap 95% CI); deep models are the 3-seed
ensemble (mean of risk ranks):

| Model | CPTAC-LUAD | CPTAC-CCRCC | CPTAC-UCEC |
|---|---|---|---|
| B1 clinical Cox | 0.650 (0.57-0.72) | 0.741 (0.63-0.84) | 0.688 (0.57-0.78) |
| B2h elastic-net Cox (Hallmark) | 0.642 (0.56-0.72) | 0.672 (0.57-0.77) | 0.615 (0.49-0.73) |
| B3 SNN | 0.537 (0.44-0.64) | 0.700 (0.59-0.80) | 0.573 (0.46-0.68) |
| B5 ABMIL, ResNet-50 | 0.597 (0.51-0.67) | - | - |
| D1 SurvPath, ResNet-50 | 0.585 (0.49-0.67) | - | - |
| B4 ABMIL, UNI | 0.521 (0.43-0.61) | 0.620 (0.52-0.72) | 0.489 (0.39-0.60) |
| R0 SurvPath, UNI | 0.490 (0.40-0.57) | 0.597 (0.47-0.71) | 0.465 (0.36-0.59) |
| F | 0.597 (0.50-0.69) | 0.713 (0.60-0.82) | 0.612 (0.52-0.70) |
| A4.1 SurvPath, UNI stain-normalised | 0.513 (0.42-0.61) | 0.671 (0.56-0.77) | 0.616 (0.51-0.73) |
| A4.2 F, UNI stain-normalised | 0.596 (0.51-0.67) | 0.733 (0.64-0.83) | 0.642 (0.54-0.73) |
| Fc F, CTransPath (exploratory, section 8b) | 0.602 (0.52-0.68) | 0.764 (0.67-0.86) | 0.668 (0.57-0.75) |
| D1c SurvPath, CTransPath | 0.524 (0.44-0.61) | 0.617 (0.49-0.72) | 0.524 (0.41-0.64) |
| B5c ABMIL, CTransPath | 0.477 (0.39-0.56) | 0.587 (0.48-0.69) | 0.553 (0.46-0.66) |

(Slide models on CPTAC-CCRCC have 199 patients: one patient's slides have no features.)

Result, TCGA CV -> CPTAC: B1 0.658 -> 0.650 (LUAD), 0.724 -> 0.741 (KIRC/CCRCC), 0.768 -> 0.688
(UCEC); B2h 0.644 -> 0.642, 0.659 -> 0.672, 0.651 -> 0.615; B3 0.617 -> 0.537, 0.657 -> 0.700,
0.590 -> 0.573.
Result, F: above R0 on all three CPTAC cohorts (+0.107 / +0.116 / +0.147) and below B1 (-0.053 /
-0.028 / -0.076); intervals overlap with both. F on CPTAC vs its TCGA CV: 0.596 -> 0.597 (LUAD),
0.678 -> 0.713 (CCRCC), 0.672 -> 0.612 (UCEC).

Result, UNI slide models: R0 and B4 are at chance on CPTAC-LUAD and CPTAC-UCEC (point estimates
0.465-0.521; every interval includes 0.5) and lower than on TCGA CV (R0 0.574 / 0.601 / 0.556,
B4 0.546 / 0.621 / 0.547). On LUAD, the ResNet-50 slide models score higher on CPTAC (B5 0.597,
D1 0.585) than the UNI ones (B4 0.521, R0 0.490); the intervals overlap.

Checks on the CPTAC UNI features: the UNI and ResNet-50 CPTAC features come from the same tiles
(identical tile counts for 40 of 40 CPTAC-LUAD slides checked); the TCGA UNI features were
reproduced exactly with the same weights (section 1). Pooled CPTAC-LUAD features differ from
TCGA-LUAD by a median 0.68 TCGA standard deviations per dimension for UNI and 0.62 for
ResNet-50 (40 slides each), so this simple measure does not show a larger shift for UNI.
**The cause of the UNI slide models' drop on CPTAC is not established.** A4 (stain
normalisation) on CPTAC is the next test.

Interpretation: clinical Cox and elastic-net Cox keep their LUAD and kidney performance on
CPTAC; the SNN drops on LUAD; the UNI slide models do not transfer to CPTAC-LUAD or -UCEC. The
CPTAC intervals are wide (32-55 deaths), so differences between models under about 0.1 are not
resolved.

## 13b. How far CPTAC slides sit from TCGA slides

Method: mean-pooled slide features; PCA (10 components) fit on TCGA only, CPTAC projected; centroid
distance = mean over the 10 components of |CPTAC mean - TCGA mean| / TCGA sd; separability =
5-fold cross-validated balanced accuracy of a logistic regression telling TCGA from CPTAC slides
(all slides: TCGA 514 / 513 / 561, CPTAC 597 / 440 / 546). Figures: `embeddings_<cohort>.png`.

Result:

| | LUAD | KIRC / CCRCC | UCEC |
|---|---|---|---|
| Centroid distance, UNI / UNI + Macenko / CTransPath | 0.41 / 0.26 / 0.22 | 0.46 / 0.30 / 0.27 | 0.64 / 0.68 / 0.64 |
| TCGA vs CPTAC balanced accuracy, same order | 0.985 / 0.972 / 0.971 | 0.997 / 0.988 / 0.978 | 0.988 / 0.983 / 0.971 |

Interpretation: stain normalisation and CTransPath bring the CPTAC slides closer to TCGA on LUAD
and KIRC (centroid distance roughly halved; visible in the LUAD plot), not on UCEC; with every
encoder a linear model still tells TCGA and CPTAC slides apart almost perfectly. This summary
does not track the CPTAC survival results (stain normalisation helped SurvPath most on UCEC, where
the distance did not shrink), so it describes the shift but does not explain the CPTAC results.

## 14. Open items

All cross-validation and CPTAC experiments on UNI are complete. Running: CTransPath (D1c, B5c, Fc):
TCGA extraction, then 3 cohorts.
Final stage (after it): all tables, paired patient bootstrap for every comparison, figures
(data-efficiency curve, TCGA-vs-CPTAC embeddings, KM, calibration, forest), LaTeX table, final
audit of this file, per-experiment READMEs, report draft.
Exploratory analyses run after the final stage are kept separately in
`Exploratory_Findings.md`, so they do not change this file's results.
If time remains (exploratory): added value over clinical data (B1 + RNA / slide ensembles,
clinico-genomic Cox, within-stage c-index, clinical-only deep model); A5 hospital-signal removal;
colour-only and case-mix-controlled S6; S6 on the SurvPath paper's cohorts.
Not run: E1.4c on LUAD (no grade in TCGA-LUAD).

## 16. Paired patient bootstrap (all comparisons)

Result (delta [95% CI]; CI excluding 0 marked *; (b) = an interval edge within 0.005 of 0, borderline).
Full table: `baseline_results/final/paired_bootstrap.csv` (5,000 resamples).

Cross-validation, comparisons where the CI excludes 0:

| Comparison | LUAD | KIRC | UCEC |
|---|---|---|---|
| B1 clinical Cox vs R0 | +0.085 [0.020, 0.146]* | +0.123 [0.055, 0.186]* | +0.212 [0.138, 0.285]* |
| B2 vs R0 | +0.064 [0.004, 0.124]* (b) | +0.021 [-0.041, 0.081] | +0.082 [0.003, 0.158]* (b) |
| B2h vs R0 | +0.070 [0.005, 0.131]* | +0.058 [-0.005, 0.125] | +0.095 [0.016, 0.177]* |
| F vs R0 | +0.022 [-0.011, 0.055] | +0.078 [0.025, 0.127]* | +0.117 [0.061, 0.171]* |
| F vs B1 | -0.063 [-0.114, -0.013]* | -0.045 [-0.081, -0.009]* | -0.095 [-0.149, -0.042]* |
| F vs B3 | -0.021 [-0.079, 0.036] | +0.022 [-0.034, 0.076] | +0.082 [0.003, 0.164]* (b) |
| B3 SNN vs B1 | -0.041 [-0.107, 0.023] | -0.067 [-0.133, 0.001] (b) | -0.177 [-0.254, -0.103]* |
| B2h vs B1 | -0.015 [-0.079, 0.045] | -0.064 [-0.137, 0.011] | -0.116 [-0.200, -0.035]* |
| A4.2 vs A4.1 (clinical late fusion on normalised features) | +0.068 [0.030, 0.106]* | +0.067 [0.020, 0.112]* | +0.090 [0.036, 0.142]* |
| A4.1 vs R0 (stain normalisation, SurvPath) | -0.063 [-0.102, -0.024]* | +0.016 [-0.027, 0.061] | +0.005 [-0.056, 0.062] |
| D3a vs R0 (SurvPath without its slide branch) | +0.063 [0.003, 0.121]* (b) | - | - |

LUAD ablations with the CI including 0 (no effect detected): E1.1, E1.2 (+0.022 [-0.011, 0.055]),
E1.3, E1.4a, E1.4b (b), E1.5, E2.1-E2.4, E3.1, E3.2, E3.5a-d, A1.1-A1.5, A2.1, A2.2, A2.4, A2.5,
A3.1, D1, D2 (b), D3a vs B3, D3b vs B4, D4a, D4b, D5a, D5b, D6, D_IV, D_ES, S2, B5 vs B4, A4.2 vs F
(all cohorts). A2.3 (RNA noise) is lower than R0: -0.025 [-0.050, -0.002]* (b).

CPTAC (3-seed ensembles, same patients):

| Comparison | CPTAC-LUAD | CPTAC-CCRCC | CPTAC-UCEC |
|---|---|---|---|
| F vs R0 | +0.107 [0.043, 0.177]* | +0.115 [-0.006, 0.231] | +0.147 [0.031, 0.263]* |
| F vs B1 | -0.052 [-0.150, 0.049] | -0.032 [-0.110, 0.044] | -0.075 [-0.159, 0.009] |
| F vs B3 | +0.061 [-0.085, 0.202] | +0.011 [-0.065, 0.097] | +0.040 [-0.105, 0.183] |
| R0 vs B1 | -0.159 [-0.268, -0.049]* | -0.147 [-0.290, -0.002]* (b) | -0.222 [-0.373, -0.067]* |
| B4 vs B1 | -0.128 [-0.237, -0.012]* | -0.124 [-0.261, 0.009] | -0.198 [-0.355, -0.035]* |
| B3 vs B1 | -0.113 [-0.243, 0.019] | -0.041 [-0.156, 0.056] | -0.115 [-0.273, 0.037] |
| B2h vs B1 | -0.008 [-0.111, 0.102] | -0.070 [-0.203, 0.054] | -0.072 [-0.212, 0.072] |
| A4.1 vs R0 (stain normalisation, SurvPath) | +0.023 [-0.066, 0.115] | +0.074 [-0.045, 0.188] | +0.151 [0.027, 0.281]* |
| A4.2 vs F (stain normalisation, F) | -0.002 [-0.078, 0.079] | +0.021 [-0.049, 0.092] | +0.029 [-0.035, 0.094] |
| A4.2 vs B1 | -0.054 [-0.144, 0.037] | -0.011 [-0.091, 0.066] | -0.046 [-0.127, 0.040] |
| B5 vs B4 (ResNet-50 vs UNI ABMIL) | +0.076 [-0.025, 0.178] | - | - |
| D1 vs R0 (ResNet-50 vs UNI SurvPath) | +0.095 [-0.019, 0.208] | - | - |

Interpretation:
- Within TCGA, clinical Cox is better than F on all three cohorts, and F is better than SurvPath
  on the two cohorts not used to choose it. On CPTAC, F is better than SurvPath on LUAD and UCEC
  and cannot be distinguished from clinical Cox (all intervals include 0).
- Adding clinical data at the head helps on KIRC and UCEC (F vs R0) and on all three cohorts
  with normalised features (A4.2 vs A4.1); on LUAD with the original features (E1.2 = F) the
  gain (+0.022) is not resolved. Removing the slide raises SurvPath on LUAD (D3a, +0.063; the
  interval only just excludes 0, borderline). No E2, E3, augmentation or design change improves
  SurvPath (A2.3 is borderline worse).
- Stain normalisation's effects are cohort-specific: it hurts SurvPath on TCGA-LUAD and helps it
  on CPTAC-UCEC; elsewhere no effect is detected.
- The UNI slide models (R0, B4) are clearly below clinical Cox on CPTAC.

## 15. Sources

All under `/scratch/joyinola/indl_project/` unless noted.
- Main table (sections 1-11): `tables_luad_final/main_table.csv` (and `all_runs.csv`, built
  from `baselines/survext/<config>/<cohort>/seed<s>/fold<k>/metrics.json`).
- S3: `tables_luad_final/s3_variance.csv`. S4: `tables_luad_final/s4_missing.csv`.
- S5: `figs_draft/s5_calibration.csv`, `figs_draft/s5_calibration_detail.csv`.
- S6: `baselines/s6/s6_site_probe.csv`; S6 on A4 features: `baselines/s6_a4/s6_site_probe.csv`.
- B7: `baselines/b7/{aligned,misaligned}_luad/seed<s>/*/summary.csv`; aligned seed 1:
  `repo/jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/survpath_luad_summary_all.csv`.
- Training loss, E3 retrieval, D_ES epochs: the per-run `train_log.csv` / `metrics.json`.
- Late fusion of saved predictions: `tables_luad_final/late_fusion_b3_b4.csv` (per fold and seed,
  from the B3/B4 `predictions.csv` files).
- External: `baselines/external_scores/<config>/<tcga>_to_cptac_<cptac>/seed<s>/`, summarised in
  `tables_0450/external.csv` (2026-11-08 04:50); F external and F CV / S1_F / S4:
  `tables_0610/` (2026-11-08 06:10).
- F vs E1.2 identity: per-run `metrics.json` of `F/luad` and `E1.2/luad`.
- D4a / D4b and F LUAD: `tables_0720/main_table.csv` (2026-11-08 07:20).
- A4.1 / A4.2: `tables_0845/a4_comparisons.csv`, `tables_0845/a4_d1_comparisons_0915.csv`, `tables_0845/s4_missing.csv`; A4 feature checks: `tables_0845/a4_feature_checks.csv`.
- D1: `tables_0845/a4_d1_comparisons_0915.csv`.
- D2 and A4.2: `tables_0845/d2_a42_comparisons_1035.csv`.
- Training loss by encoder: `tables_0845/train_loss_by_encoder_luad.csv`.
- Paired bootstrap (final, 5,000 resamples; supersedes the 1,000-resample runs): `baseline_results/final/paired_bootstrap.csv` (also `$SCRATCH/indl_project/final_boot5000/`).
- B5c (ABMIL on CTransPath) vs B4: `final_1215/b5c_vs_b4.csv`.
- TCGA vs CPTAC embeddings: `final_1315/figures/embeddings_summary.csv`, `embeddings_<cohort>.png`.
- CTransPath (D1c, Fc): `final_1315/ctranspath_comparisons.csv`, `final_1315/paired_bootstrap.csv`, `final_1315/paired_bootstrap_fc_extra.csv`; CTransPath on CPTAC: `final_1315/cptac_ctranspath.csv`.
- A4 CPTAC: `tables_1130/external.csv` (2026-11-08 11:30).
- S1 for the Cox models: `tables_0450/main_table.csv`.
- CPTAC UNI feature checks: `tables_0450/cptac_feature_checks.csv`.
- F selection log: header of `repo/configs/ablations/F.yaml`.
- SurvPath paper SNN numbers: `repo/results/omics_repro_seed1_ep20/comparison_vs_paper.csv`.
