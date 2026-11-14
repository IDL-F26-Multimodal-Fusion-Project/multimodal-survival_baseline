# Architecture and ablation checklist

Every configuration we trained (table also in `docs/ablation_checklist.csv`), with the parts of the model it uses ticked. Generated from
`configs/ablations/*.yaml`, `configs/exploratory/*.yaml`, `survext/baselines/cox.py` and the per-run
results in `baseline_results/runs/` (c-index = mean over 3 seeds × 5 hospital-held-out folds;
Cox baselines are deterministic, 1 seed × 5 folds). Section 3 says which parts are isolated and which are not.

## 1. The moving parts

| Part | Reference R0 (SurvPath) | Final model F | What we varied |
|---|---|---|---|
| Slides | ✓ | ✓ | removed (D3a, B3), slide-only (D3b, B4) |
| RNA | ✓ | ✓ | removed (D3b, B4), RNA-only (D3a, B3, B2) |
| Clinical: age, stage, grade | · | ✓ (late fusion) | tokens vs late (E1), drop one variable (E1.4, F-ns), shuffled (E1.5) |
| Slide encoder | UNI | UNI | CTransPath (D1c, B5c, Fc), ResNet-50 (D1, B5), UNI + Macenko (A4) |
| Slide input | 4,096 sampled tiles | 4,096 sampled tiles | 1,024 tiles (A1.1), 16 k-means prototypes (X2) |
| RNA input | 50 Hallmark pathway tokens, min-max | same | 331 pathways (D2), rank / per-gene z scaling (A2.4/5), one gene vector (B3) |
| Slide–RNA fusion | co-attention, 1 head, 1 block | same | 2 heads (D4a), 2 blocks (D4b), single branch (D3) |
| Clinical fusion | none | late (concat at the head) | tokens in attention (E1.1, E1.3) |
| Loss | discrete-time NLL, α 0.5, 4 bins per fold | same | α 0 / 0.9 (D5), 8 bins (D6), global bins (S2), Cox (X2) |
| Regularisation / training | none, 20 epochs, last epoch | same | augmentation (A1–A3), modality dropout (E2), pretraining (E3), early stopping (D_ES), label fraction (E3.5) |
| Evaluation split | hospital-held-out | hospital-held-out | random folds (S1); CPTAC external test |

Legend: ✓ used, · not used. Grade is ticked where the config includes it, but TCGA-LUAD has no grade
(the column is constant and dropped), so on LUAD the clinical input is age + stage only. CPTAC ✓ = also
scored on the matching CPTAC cohort after an all-TCGA fit. c-index columns: LUAD / KIRC / UCEC, blank = not
run on that cohort (most single-part ablations were run on LUAD, the development cohort, by design).

## 2. Checklist

### Final model and reference

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **F** | Final model: R0 + E1.2 | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | late | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.596 | 0.678 | 0.672 |
| **Fc** | F on CTransPath features | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | CTransPath | 4096 tiles | 50 Hallmark tokens | co-attention | late | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.613 | 0.706 | 0.709 |
| **R0** | SurvPath, UNI, 50 Hallmarks, per-fold bins, same recipe as our main.py LUAD runs | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.574 | 0.601 | 0.556 |

### Baselines

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **B1** | Clinical Cox (CoxPH) | Cox | · | · | ✓ | ✓ | ✓ |  |  |  | — | linear (Cox) | Cox (penalised) | — | hospital | ✓ | 0.658 | 0.724 | 0.768 |
| **B2** | Elastic-net Cox on all genes | Cox | · | ✓ | · | · | · |  |  | all genes (z-scored) | — | none | Cox (penalised) | — | hospital | · | 0.638 | 0.622 | 0.638 |
| **B2h** | Elastic-net Cox on the 4,241 Hallmark genes | Cox | · | ✓ | · | · | · |  |  | 4,241 Hallmark genes | — | none | Cox (penalised) | — | hospital | ✓ | 0.644 | 0.659 | 0.651 |
| **B3** | SNN on RNA only (all Hallmark genes, one vector) | SNN | · | ✓ | · | · | · |  |  | 4,241 genes (1 vector) | — | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.617 | 0.657 | 0.590 |
| **B4** | ABMIL on slides only (UNI) | ABMIL | ✓ | · | · | · | · | UNI | 4096 tiles |  | — | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.546 | 0.621 | 0.547 |
| **B5** | ABMIL on ResNet-50 (ImageNet) features, LUAD | ABMIL | ✓ | · | · | · | · | ResNet-50 | 4096 tiles |  | — | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.542 |  |  |
| **B5c** | ABMIL on CTransPath features | ABMIL | ✓ | · | · | · | · | CTransPath | 4096 tiles |  | — | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.541 | 0.635 | 0.575 |

### A: augmentation and stain normalisation (vs R0; A4.2 vs F)

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **A1.1** | SurvPath, 1024 patches per epoch | SurvPath | ✓ | ✓ | · | · | · | UNI | 1024 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | · | 0.548 |  |  |
| **A1.2** | SurvPath + patch masking p=0.25 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | patch mask 0.25 | hospital | · | 0.558 |  |  |
| **A1.3** | SurvPath + feature noise 0.1 sd | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | feat noise 0.1 | hospital | · | 0.563 |  |  |
| **A1.4** | SurvPath + slide drop p=0.5 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | slide drop 0.5 | hospital | · | 0.576 |  |  |
| **A1.5** | SurvPath + feature dropout p=0.1 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | feat dropout 0.1 | hospital | · | 0.561 |  |  |
| **A2.1** | SurvPath + pathway masking p=0.1 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | pathway mask 0.1 | hospital | · | 0.557 |  |  |
| **A2.2** | SurvPath + gene dropout p=0.1 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | gene dropout 0.1 | hospital | · | 0.561 |  |  |
| **A2.3** | SurvPath + RNA noise sd=0.05 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | RNA noise 0.05 | hospital | · | 0.549 |  |  |
| **A2.4** | SurvPath, rank-scaled RNA | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens, rank scaling | co-attention | none | NLL a=0.5, 4 bins | — | hospital | · | 0.571 |  |  |
| **A2.5** | SurvPath, per-gene z-scored RNA | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens, zscore_gene scaling | co-attention | none | NLL a=0.5, 4 bins | — | hospital | · | 0.585 |  |  |
| **A3.1** | SurvPath + within-bin mixup p=0.5 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | mixup 0.5 | hospital | · | 0.561 |  |  |
| **A4.1** | SurvPath on Macenko-normalised UNI features | SurvPath | ✓ | ✓ | · | · | · | UNI + Macenko | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.510 | 0.617 | 0.561 |
| **A4.2** | F on Macenko-normalised UNI features | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI + Macenko | 4096 tiles | 50 Hallmark tokens | co-attention | late | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.579 | 0.684 | 0.651 |

### D: design choices (vs R0)

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **D1** | SurvPath on ResNet-50 features | SurvPath | ✓ | ✓ | · | · | · | ResNet-50 | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.569 |  |  |
| **D1c** | SurvPath on CTransPath features | SurvPath | ✓ | ✓ | · | · | · | CTransPath | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | ✓ | 0.537 | 0.618 | 0.604 |
| **D2** | SurvPath with 331 combine pathways | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 331 pathway tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | · | 0.546 |  |  |
| **D3a** | SurvPath RNA branch only | SurvPath-ext | · | ✓ | · | · | · |  |  | 50 Hallmark tokens | single branch (RNA) | none | NLL a=0.5, 4 bins | — | hospital | · | 0.637 |  |  |
| **D3b** | SurvPath slide branch only | SurvPath-ext | ✓ | · | · | · | · | UNI | 4096 tiles |  | single branch (slide) | none | NLL a=0.5, 4 bins | — | hospital | · | 0.570 |  |  |
| **D4a** | SurvPath, 2 attention heads | SurvPath-ext | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention (2 heads) | none | NLL a=0.5, 4 bins | — | hospital | · | 0.569 |  |  |
| **D4b** | SurvPath, 2 attention blocks | SurvPath-ext | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention (2 blocks) | none | NLL a=0.5, 4 bins | — | hospital | · | 0.588 |  |  |
| **D5a** | SurvPath, NLL alpha 0 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.0, 4 bins | — | hospital | · | 0.548 |  |  |
| **D5b** | SurvPath, NLL alpha 0.9 | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.9, 4 bins | — | hospital | · | 0.577 |  |  |
| **D6** | SurvPath, 8 bins | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 8 bins | — | hospital | · | 0.564 |  |  |
| **D_ES** | R0 with early stopping on a hospital-held-out inner validation set (20%) | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | 20% inner val + early stop | hospital | · | 0.554 |  |  |
| **D_IV** | R0 trained without an inner-validation 20% of hospitals, last epoch tested | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | 20% inner val | hospital | · | 0.550 |  |  |

### E1: clinical data (vs R0)

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **E1.0** | survpath_ext with no extensions (equivalence check against R0) — no separate row: gives metrics identical to R0 (same initialisation), checked by a test | SurvPath-ext | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | · |  |  |  |
| **E1.1** | SurvPath + clinical tokens in attention | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | tokens | NLL a=0.5, 4 bins | — | hospital | · | 0.553 |  |  |
| **E1.2** | SurvPath + clinical late fusion | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | late | NLL a=0.5, 4 bins | — | hospital | · | 0.596 |  |  |
| **E1.3** | SurvPath + clinical tokens with training-time masking p=0.3 | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | tokens, mask p=0.3 | NLL a=0.5, 4 bins | — | hospital | · | 0.564 |  |  |
| **E1.4a** | SurvPath + clinical tokens without age | SurvPath-ext | ✓ | ✓ | · | ✓ | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | tokens | NLL a=0.5, 4 bins | — | hospital | · | 0.578 |  |  |
| **E1.4b** | SurvPath + clinical tokens without stage | SurvPath-ext | ✓ | ✓ | ✓ | · | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | tokens | NLL a=0.5, 4 bins | — | hospital | · | 0.547 |  |  |
| **E1.4c** | SurvPath + clinical tokens without grade — not run (TCGA-LUAD has no grade) | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | tokens | NLL a=0.5, 4 bins | — | hospital | · |  |  |  |
| **E1.5** | SurvPath + shuffled clinical tokens (control) | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | tokens, shuffled | NLL a=0.5, 4 bins | — | hospital | · | 0.548 |  |  |

### E2: modality dropout (vs R0)

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **E2.1** | SurvPath + modality dropout p=0.1 (learned missing tokens) | SurvPath-ext | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | modality dropout 0.1 | hospital | · | 0.566 |  |  |
| **E2.2** | SurvPath + modality dropout p=0.2 (learned missing tokens) | SurvPath-ext | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | modality dropout 0.2 | hospital | · | 0.552 |  |  |
| **E2.3** | SurvPath + modality dropout p=0.3 (learned missing tokens) | SurvPath-ext | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | modality dropout 0.3 | hospital | · | 0.551 |  |  |
| **E2.4** | SurvPath + modality dropout p=0.2, zero fill | SurvPath-ext | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | modality dropout 0.2 (zero fill) | hospital | · | 0.566 |  |  |

### E3: contrastive pretraining and label efficiency (vs R0)

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **E3.1** | SurvPath + contrastive pretraining (pool = fold + other cohorts) | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | InfoNCE pretrain | hospital | · | 0.573 |  |  |
| **E3.2** | SurvPath + contrastive pretraining (pool = this fold only) | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | InfoNCE pretrain (fold only) | hospital | · | 0.568 |  |  |
| **E3.5a** | SurvPath, 25% of training labels | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | 25% labels | hospital | · | 0.551 |  |  |
| **E3.5b** | SurvPath, 50% of training labels | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | 50% labels | hospital | · | 0.529 |  |  |
| **E3.5c** | SurvPath + pretraining, 25% of training labels | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | InfoNCE pretrain; 25% labels | hospital | · | 0.557 |  |  |
| **E3.5d** | SurvPath + pretraining, 50% of training labels | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | InfoNCE pretrain; 50% labels | hospital | · | 0.532 |  |  |

### S: evaluation checks

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **S1_B1** | Clinical Cox (CoxPH), random folds | Cox | · | · | ✓ | ✓ | ✓ |  |  |  | — | linear (Cox) | Cox (penalised) | — | random | · | 0.667 | 0.752 | 0.763 |
| **S1_B2** | Elastic-net Cox on all genes, random folds | Cox | · | ✓ | · | · | · |  |  | all genes (z-scored) | — | none | Cox (penalised) | — | random | · | 0.653 | 0.702 | 0.646 |
| **S1_B2h** | Elastic-net Cox on the 4,241 Hallmark genes, random folds | Cox | · | ✓ | · | · | · |  |  | 4,241 Hallmark genes | — | none | Cox (penalised) | — | random | · | 0.617 | 0.707 | 0.672 |
| **S1_B3** | SNN on random (not hospital-held-out) folds | SNN | · | ✓ | · | · | · |  |  | 4,241 genes (1 vector) | — | none | NLL a=0.5, 4 bins | — | random | · | 0.573 | 0.699 | 0.576 |
| **S1_B4** | ABMIL on random (not hospital-held-out) folds | ABMIL | ✓ | · | · | · | · | UNI | 4096 tiles |  | — | none | NLL a=0.5, 4 bins | — | random | · | 0.560 | 0.661 | 0.597 |
| **S1_R0** | SurvPath on random (not hospital-held-out) folds, to measure how much random splits overstate c-index | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | random | · | 0.548 | 0.626 | 0.564 |
| **S1_F** | F on random (not hospital-held-out) folds | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | late | NLL a=0.5, 4 bins | — | random | · | 0.615 | 0.726 | 0.692 |
| **S2_global_bins** | R0 with bin edges from the whole cohort (old main.py behaviour) - size of the leakage | SurvPath | ✓ | ✓ | · | · | · | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins, global bins | — | hospital | · | 0.555 |  |  |

### X: exploratory (after F was fixed)

| ID | What | Model | Slides | RNA | Age | Stage | Grade | Slide encoder | Slide input | RNA input | Slide–RNA fusion | Clinical fusion | Loss | Regularisation / training | Split | CPTAC | LUAD | KIRC | UCEC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **X2.1** | SurvPath on 16 prototype tokens, NLL | SurvPath | ✓ | ✓ | · | · | · | UNI | 16 prototypes | 50 Hallmark tokens | co-attention | none | NLL a=0.5, 4 bins | — | hospital | · | 0.551 | 0.598 | 0.567 |
| **X2.2** | SurvPath on 16 prototype tokens, Cox loss batch 64 | SurvPath | ✓ | ✓ | · | · | · | UNI | 16 prototypes | 50 Hallmark tokens | co-attention | none | Cox, batch 64 | — | hospital | ✓ | 0.601 | 0.685 | 0.650 |
| **X2.3** | F on 16 prototype tokens, Cox loss batch 64 | SurvPath-ext | ✓ | ✓ | ✓ | ✓ | ✓ | UNI | 16 prototypes | 50 Hallmark tokens | co-attention | late | Cox, batch 64 | — | hospital | ✓ | 0.624 | 0.732 | 0.716 |
| **X2.3-ns** | F on 16 prototype tokens, Cox loss, without stage | SurvPath-ext | ✓ | ✓ | ✓ | · | ✓ | UNI | 16 prototypes | 50 Hallmark tokens | co-attention | late | Cox, batch 64 | — | hospital | · | 0.612 | 0.712 | 0.671 |
| **X2.4** | ABMIL on 16 prototype tokens, Cox loss batch 64 | ABMIL | ✓ | · | · | · | · | UNI | 16 prototypes |  | — | none | Cox, batch 64 | — | hospital | ✓ | 0.557 | 0.667 | 0.627 |
| **F-ns** | F without stage (age, grade) | SurvPath-ext | ✓ | ✓ | ✓ | · | ✓ | UNI | 4096 tiles | 50 Hallmark tokens | co-attention | late | NLL a=0.5, 4 bins | — | hospital | · | 0.585 | 0.613 | 0.595 |
| **B1ns** | Clinical Cox without stage | Cox | · | · | ✓ | · | ✓ |  |  |  | — | linear (Cox) | Cox (penalised) | — | hospital | · | 0.529 | 0.655 | 0.665 |

### Not configs, but part of the comparison

| ID | What | Parts | Result |
|---|---|---|---|
| B6 | SurvPath on slides + RNA | = R0 | see R0 |
| B6 late fusion | rank-average of the saved B3 (SNN, RNA) and B4 (ABMIL, slides) risks | slides ✓ RNA ✓, no learned fusion | 0.605 / 0.664 / 0.595 vs B3 0.617 / 0.657 / 0.590 |
| B7 | SurvPath via `main.py` with the released RNA misalignment vs fixed | slides ✓ RNA ✓ (misaligned / aligned) | LUAD 0.558 misaligned vs 0.560 aligned |
| S3 | seed vs fold variance of R0/F | analysis of existing runs | `baseline_results/final/s3_variance.csv` |
| S4 | SurvPath-ext models (E2, F, Fc, A4.2, D3, D4, S1_F) scored with the slide or the RNA removed at test time | test-time removal, no retraining | `baseline_results/final/s4_missing.csv` |
| S5 | calibration at 12/24/36 months | analysis of existing runs | `baseline_results/final/figures/` |
| S6 | predict the hospital from pooled slide / RNA features | probe, not a survival model | UNI slides 0.84–0.90 balanced accuracy vs RNA 0.15–0.38 (chance 0.07–0.10) |

## 3. Is every part isolated?

A part is isolated when two runs differ in that part only. Δ = c-index of the first run minus the second,
LUAD / KIRC / UCEC (– = not run on that cohort). Signs only; for which differences are distinguishable from
zero see the paired bootstrap in `baseline_results/final/paired_bootstrap.csv`.

| Part | Isolating comparison | Δ LUAD / KIRC / UCEC | Status |
|---|---|---|---|
| Slides (removed from SurvPath) | D3a (RNA branch only) − R0 | +0.063 / – / – | LUAD only; S4 (test-time removal from F) on all 3 |
| RNA (removed from SurvPath) | D3b (slide branch only) − R0 | -0.004 / – / – | LUAD only; S4 (test-time removal from F) on all 3 |
| Clinical, late fusion | F − R0 | +0.022 / +0.077 / +0.116 | ✓ all 3 |
| Clinical, as attention tokens | E1.1 − R0 | -0.021 / – / – | LUAD only |
| Clinical fusion: late vs tokens | E1.2 − E1.1 | +0.043 / – / – | LUAD only |
| Clinical content (control) | E1.5 shuffled − E1.1 | -0.005 / – / – | LUAD only |
| Stage | F − F-ns | +0.011 / +0.065 / +0.077 | ✓ all 3 (late fusion); also E1.1 − E1.4b on LUAD: +0.006 |
| Stage, in the clinical Cox | B1 − B1ns | +0.129 / +0.069 / +0.103 | ✓ all 3 |
| Age | E1.1 − E1.4a | -0.025 / – / – | LUAD only, tokens mode; not in F (late) |
| Grade | E1.4c not run | – / – / – | ✗ not isolated (LUAD has no grade; not run on KIRC/UCEC) |
| Slide encoder: CTransPath vs UNI (SurvPath) | D1c − R0 | -0.037 / +0.017 / +0.048 | ✓ all 3 |
| Slide encoder: CTransPath vs UNI (F) | Fc − F | +0.017 / +0.028 / +0.037 | ✓ all 3 |
| Slide encoder: CTransPath vs UNI (ABMIL) | B5c − B4 | -0.005 / +0.014 / +0.028 | ✓ all 3 |
| Slide encoder: ResNet-50 vs UNI | D1 − R0; B5 − B4 | -0.005; -0.004 (LUAD) | LUAD only |
| Stain normalisation (Macenko) | A4.1 − R0 | -0.064 / +0.016 / +0.005 | ✓ all 3 |
| Stain normalisation in F | A4.2 − F | -0.017 / +0.006 / -0.021 | ✓ all 3 |
| Number of tiles (1,024 vs 4,096) | A1.1 − R0 | -0.026 / – / – | LUAD only |
| Prototype slide summary (16 tokens) | X2.1 − R0 | -0.023 / -0.003 / +0.011 | ✓ all 3 |
| Cox loss (on prototypes) | X2.2 − X2.1 | +0.050 / +0.087 / +0.083 | ✓ all 3, but only with prototypes |
| Cox loss on full tile bags | not run | – / – / – | ✗ not isolated (Cox needs patient batches; we only ran it on prototypes) |
| Clinical, given prototypes + Cox | X2.3 − X2.2 | +0.023 / +0.047 / +0.066 | ✓ all 3 |
| Stage, given prototypes + Cox | X2.3 − X2.3-ns | +0.012 / +0.020 / +0.045 | ✓ all 3 |
| RNA pathway set (331 vs 50) | D2 − R0 | -0.028 / – / – | LUAD only |
| RNA scaling (rank / per-gene z) | A2.4 − R0; A2.5 − R0 | -0.003; +0.011 | LUAD only |
| Attention heads (2) | D4a − R0 | -0.005 / – / – | LUAD only |
| Attention blocks (2) | D4b − R0 | +0.014 / – / – | LUAD only |
| NLL α (0 / 0.9 vs 0.5) | D5a − R0; D5b − R0 | -0.026; +0.003 | LUAD only |
| Number of bins (8 vs 4) | D6 − R0 | -0.010 / – / – | LUAD only |
| Bin edges from whole cohort (leakage) | S2 − R0 | -0.019 / – / – | LUAD only |
| Early stopping | D_ES − D_IV | +0.004 / – / – | LUAD only |
| Slide augmentations | A1.2 … A1.5 − R0 | -0.016, -0.011, +0.002, -0.013 | LUAD only |
| RNA augmentations | A2.1 … A2.3 − R0 | -0.017, -0.013, -0.025 | LUAD only |
| Mixup | A3.1 − R0 | -0.013 / – / – | LUAD only |
| Modality dropout | E2.1 … E2.4 − R0 | -0.008, -0.022, -0.023, -0.008 | LUAD only |
| Contrastive pretraining | E3.1 − R0; E3.2 − R0 | -0.001; -0.006 | LUAD only |
| Pretraining with fewer labels | E3.5c − E3.5a (25%); E3.5d − E3.5b (50%) | +0.006; +0.003 | LUAD only |
| Hospital-held-out vs random folds | S1_X − X for B1, B2, B2h, B3, B4, R0, F | R0: -0.026 / +0.025 / +0.008; F: +0.019 / +0.048 / +0.020 | ✓ all 3 |
| RNA aligned to the right patient | B7 misaligned vs aligned | −0.002 (LUAD) | LUAD only |

### Gaps: parts that are not isolated

1. **Clinical + RNA without slides, and clinical + slides without RNA, as trained models.** We only removed a
   modality from F at test time (S4), not in training. This is the cleanest test of whether slides or RNA add
   anything over clinical data, and it is missing.
2. **Clinical data alone in the deep model.** The only clinical-only model is the Cox baseline B1, a different
   model class, so "deep model vs Cox" and "clinical vs multimodal" are confounded when comparing F with B1.
3. **Age and grade inside F.** Age is isolated only in tokens mode on LUAD (E1.4a); grade is never isolated.
   Stage is isolated in F (F-ns) and in the Cox baseline (B1ns).
4. **Cox loss without prototypes.** Cox loss and the prototype summary are separated (X2.1, X2.2), but Cox on the
   full tile bags was not run, so the Cox gain is shown only on prototypes.
5. **Cohorts.** Single-part ablations (A1–A3, D2–D6, E1–E3) are LUAD only, by the pre-registered design
   (LUAD = development cohort). Only the encoder, stain normalisation, clinical late fusion, stage, prototypes,
   Cox loss and the split checks are isolated on all three cohorts.
6. **Combinations with F.** Augmentation, modality dropout and pretraining were tested on R0 only; none was
   stacked on F, because none passed the selection rule.
7. **E1.0** (survpath_ext with every switch off) gives metrics identical to R0, so the SurvPath-ext and
   SurvPath rows are directly comparable.
