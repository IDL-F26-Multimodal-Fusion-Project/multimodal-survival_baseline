# SurvPath reproduction: Table 1 on BLCA, BRCA, COADREAD, HNSC, STAD

_Run 2026-10-23 on Narval (branch `samuel/repro-survpath`)._

Goal: retrain SurvPath (Jaume et al., CVPR 2024) on the paper's own five TCGA cohorts, using
the paper's released labels, RNA and splits, with CTransPath patch features we extracted
ourselves, and compare our c-index with the paper's Table 1.

## Results

Validation c-index and integrated Brier score (IBS), mean ± sd over the 5 site-stratified
folds (sd with ddof=1), from the **final epoch** (epoch 20) of each fold, as main.py reports.
Paper values are SurvPath's c-index from Table 1. Regenerate with
`python scripts/collect_repro.py --markdown`.

<!-- results table: start -->
| Cohort | Folds | Our c-index | Paper c-index | Diff | Our IBS |
|---|---|---|---|---|---|
| BLCA | 5 | 0.572 ± 0.086 | 0.625 ± 0.056 | -0.053 | 0.338 ± 0.074 |
| BRCA | 5 | 0.615 ± 0.174 | 0.655 ± 0.089 | -0.040 | 0.065 ± 0.027 |
| COADREAD | 5 | 0.632 ± 0.109 | 0.673 ± 0.170 | -0.041 | 0.196 ± 0.104 |
| HNSC | 5 | 0.607 ± 0.065 | 0.600 ± 0.061 | +0.007 | 0.209 ± 0.041 |
| STAD | 5 | 0.585 ± 0.107 | 0.592 ± 0.047 | -0.007 | 0.210 ± 0.048 |
| Overall (5 cohorts) | | 0.602 | 0.629 | -0.027 | |
<!-- results table: end -->

"Overall" is the mean of the five per-cohort means (the paper's 0.629 is computed the same
way). No IBS was exactly 0 (the value core_utils returns when sksurv fails).

Summary: overall c-index 0.602 vs 0.629 (-0.027). HNSC and STAD are within 0.01 of the paper;
BLCA, BRCA and COADREAD are 0.04-0.05 lower, each within about one of the paper's fold sds. Fold
spreads are large (single folds range 0.37-0.80), so differences of this size are within
fold-to-fold noise for one seed.

Per-fold values: `results/repro_survpath/folds_all.csv` (not committed; results stay on Narval).

## Exact command

Features (one SLURM array per cohort; `jobs/2026-10-23_samuel_ctranspath_paper_cohorts/run.sh <cohort> <n_tasks>`):
```
sbatch --account=rpp-uanazodo --array=0-<n_tasks-1> --time=02:00:00 --job-name=<cohort>-ctranspath \
  slurm/gpu.sbatch wsi_pipeline/tile_embed/embed_slides.py \
  --slides-dir $SLIDES_ROOT/tcga_<cohort>/slides \
  --out-dir $FEATURES_ROOT/ctranspath/pt_files --encoder ctranspath
```
Array sizes: BLCA 17, BRCA 38, COADREAD 12, HNSC 17, STAD 14.

Training (one job per fold, i = 0..4; `jobs/2026-10-23_samuel_survpath_repro/run.sh <cohort>`):
```
sbatch --account=rpp-uanazodo --time=03:00:00 --job-name=repro-<cohort>-f$i slurm/gpu.sbatch main.py \
  --study tcga_<cohort> --task survival \
  --label_file datasets_csv/metadata/tcga_<cohort>.csv \
  --omics_dir datasets_csv/raw_rna_data/combine/<cohort> \
  --data_root_dir $FEATURES_ROOT/ctranspath/pt_files \
  --split_dir splits --which_splits 5foldcv --k 5 --k_start $i --k_end $((i+1)) \
  --results_dir repro_survpath/<cohort>/fold_$i \
  --modality survpath --type_of_path combine --label_col survival_months_dss \
  --encoding_dim 768 --bag_loss nll_surv --n_classes 4 --num_patches 4096 \
  --wsi_projection_dim 256 --batch_size 1 --opt radam --lr 0.0005 --reg 0.0001 \
  --alpha_surv 0.5 --weighted_sample --max_epochs 20 \
  --encoding_layer_1_dim 8 --encoding_layer_2_dim 16 --encoder_dropout 0.25 --seed 1 \
  --fix_omics_alignment
```

## What matches the paper

- Cohorts, labels (DSS: `survival_months_dss` / `censorship_dss`), 4 survival bins, RNA
  ("combine" = 281 Reactome + 50 Hallmark pathways = 331 tokens) and the 5-fold
  site-stratified splits are the paper's released files in this repo, unmodified.
- Every slide in the paper's metadata is on disk and was featurised: BLCA 423, BRCA 931,
  COADREAD 301, HNSC 414, STAD 343 (all `[N, 768]`, no NaN/Inf; `docs/features_status.md`).
- 256×256 patches at 20× (0.5 µm/px), CTransPath (Swin-T) 768-d features, 4,096 patches
  sampled per patient in training, all patches at validation (the dataset class samples only
  when `split_key == "train"`).
- Bin-edge code left exactly as released.

## Deviations from the paper

1. **RNA–patient alignment fixed.** `--fix_omics_alignment` pairs each patient's RNA by
   `case_id`. The released code pairs by row position, which gives patients other patients'
   RNA. The paper's numbers were presumably produced with the released behaviour.
2. **Feature extraction pipeline.** The paper used CLAM (Otsu segmentation, CLAM's patching)
   and the original CTransPath checkpoint. We used our own `embed_slides.py`: tissue mask by
   Otsu on HSV saturation of a 2048-px thumbnail, keep tiles with ≥50% tissue, read at the
   pyramid level closest to 0.5 µm/px and resize to 256, then resize to 224 with ImageNet
   mean/std. Weights: the timm conversion `1aurent/swin_tiny_patch4_window7_224.CTransPath`
   (numerically checked against the original `ctranspath.pth`; see `wsi_pipeline/encoders.py`).
   Tile sets per slide will differ from CLAM's.
3. **Hyperparameters chosen from the paper's description, not a released command.** The
   README defers to `scripts/` and the paper; `scripts/survpath.sh` is an lr × weight-decay
   sweep with `--max_epochs 2` on UNI features, so it is not the Table 1 run. Values used are
   listed above. Left at code defaults: `--lr_scheduler cosine`, `--warmup_epochs 1`,
   `--reg_type None`, no Nyström attention. Metrics are from the last epoch (no early stopping
   or model selection), as in the released training loop.
4. **One seed** (seed 1), one run per fold.
5. **BRCA uses all subtypes.** The released `_clean_label_data` intends to keep only IDC for
   BRCA but tests `"IDC" in series`, which checks the index, not the values, so the filter
   never fires: all 871 BRCA patients (767 of 931 slides are IDC) are used. Kept as released;
   whether the paper's BRCA result is IDC-only is an open question.
6. **COADREAD slide-id case.** `TCGA-F5-6861-01Z-00-DX1` has an uppercase UUID on disk and a
   lowercase one in `tcga_coadread.csv`. Its feature file was symlinked under the lowercase
   name in `$FEATURES_ROOT/ctranspath/pt_files`, so the patient is kept (checked: all 301 slide
   ids resolve through the loader's own path rule). The COADREAD entry in
   `docs/features_status.md` (300/301, one "missing") predates the symlink. No slides dropped in
   any cohort; no `_available.csv` files were needed.
7. **sd convention.** We report sample sd (ddof=1); the paper does not state its convention.

## Timings (2026-10-23, Eastern; A100, account rpp-uanazodo)

| Step | Time |
|---|---|
| Extraction speed (A3 test, 2 BLCA slides, 19,039 tiles) | ~200 tiles/s, ~48 s/slide incl. model load |
| Extraction, BLCA (17 tasks) | 13:03 → 13:48; mean task 28 min |
| Extraction, BRCA (38 tasks) | 13:21 → 13:53; mean task 18 min |
| Extraction, COADREAD (12 tasks) | 13:34 → 14:06; mean task 25 min |
| Extraction, HNSC (17 tasks) | 13:39 → 14:07; mean task 20 min |
| Extraction, STAD (14 tasks) | 13:44 → 14:16; mean task 22 min |
| Feature verification (CPU, per cohort) | a few minutes once scheduled (queue wait on def-uanazodo-ab up to ~15 min) |
| Smoke test (BLCA fold 0, 1 epoch, 195 patients) | 62 s script, ~45–60 s/epoch |
| Training, BLCA (5 folds in parallel) | 14:05 → 14:38; ~33 min/fold |
| Training, BRCA | 14:08 → 15:29; ~80 min/fold |
| Training, HNSC | 14:17 → 14:58; 31–41 min/fold |
| Training, COADREAD | submitted 15:37 (held for the slide-id decision above); ran 15:44 → 16:19, 26–30 min/fold |
| Training, STAD | submitted 15:37 (features passed at 14:44; submission was delayed); ran 15:52 → 16:24, 26–32 min/fold |
