# Reproducing the SurvPath WSI baselines on Narval

> **Summary:** this pipeline turns raw TCGA slides into CTransPath/UNI patch features, then
> trains and scores 13 WSI baseline models against the SurvPath paper's Table 1. It now covers
> 8 cohorts (the paper's original 5, plus our 3 target cohorts LUAD/KIRC/UCEC), listed in
> `config/cohorts.txt`. There is no Table 1 reference value for LUAD/KIRC/UCEC, and those 3 don't
> have a `datasets_csv` label file yet either -- see `docs/audits/` for the exact gap. Environment
> setup below is now `source scripts/narval/env.sh` (see root README) instead of a one-off
> `pip install` block.

The whole pipeline: raw TCGA slides → patches → CTransPath + UNI features → Table 1 baselines.
Run every command from the **repo root** (the folder with `main.py`) unless a step says otherwise.

| Step | Where | Time (rough) |
|---|---|---|
| 0. Fix the training code | login node | 1 min |
| 1. Environment + encoder weights | login node | 15 min |
| 2. Download 2,411 slides (~2.6 TB) | login node, in tmux | ~1–2 days, depending on GDC speed |
| 3. Extract features (40-task GPU array) | compute nodes | ~1–3 h per task |
| 4. Train (GPU array, `--list` for the exact count) | compute nodes | ~0.5–8 h per task |
| 5. Summarize vs. Table 1 | login node | 1 min |

## 0. Apply the code fixes

```bash
python wsi_pipeline/apply_wsi_fixes.py
```
Safe to run again. It recognizes the four omics edits you already made, and it does the following:
- makes the patch-feature size follow `--encoding_dim` (768 = CTransPath, 1024 = UNI; it was hard-coded to 1024);
- adds `--fix_omics_alignment` (off by default, which keeps the released behaviour);
- guards the missing MOTCat import.

## 1. Environment and weights (login node)

```bash
cp config/paths.example.env config/paths.env    # first time only; then edit PROJ
bash scripts/narval/setup_env.sh                # first time only; builds the venv
source scripts/narval/env.sh                    # every time, before anything below
huggingface-cli login          # UNI is gated: request access at huggingface.co/MahmoodLab/UNI first
cd wsi_pipeline
python -c "from encoders import build_encoder as b; b('ctranspath'); b('uni'); print('weights cached')"
cd ..
```
`env.sh` loads `openslide`/`opencv`/`scipy-stack` modules and activates the venv -- see root README
and `scripts/narval/env.sh` if you get an import error. CTransPath is loaded from a timm-format copy
on the Hugging Face Hub. Its outputs were checked to be identical to the original `ctranspath.pth`,
so the special patched `timm` from the TransPath repo is not needed.

## 2. Download the slides (login node)

1. Get the **gdc-client** Linux binary from the GDC Data Transfer Tool page
   (https://gdc.cancer.gov/access-data/gdc-data-transfer-tool), unzip it, and put it at `~/bin/gdc-client`.
2. Check space with `diskusage_report`. Scratch needs ~3 TB free (slides + ~230 GB of features).
3. Run:
   ```bash
   tmux new -s gdc
   bash wsi_pipeline/download_slides.sh        # detach: Ctrl-b d ; reattach: tmux attach -t gdc
   ```
   Re-run it if it stops; completed files are skipped. The manifests in `wsi_pipeline/manifests/` were built
   from the repo's metadata with `make_manifests.py`. All slides were found on GDC.

Note: `$SCRATCH` purges files untouched for 60 days. Once features exist you can delete the `.svs` files.

## 3. Extract features

```bash
sbatch --account="$SLURM_ACCOUNT" --array=0 wsi_pipeline/slurm/extract_features.sbatch     # pilot: 1 of 40 chunks
# check slurm_logs/*extract*_0.out: one line per slide with patch count and seconds; then:
sbatch --account="$SLURM_ACCOUNT" --array=1-39 wsi_pipeline/slurm/extract_features.sbatch
```
- If `def-uanazodo-ab` is slow to schedule, try `--account=rpp-uanazodo` instead.
- Each slide is patched once (Otsu tissue mask, 256×256 at 20×; 40× slides are read at 512 px and downsampled), then fed to both encoders.
- Output: `$FEATURES_ROOT/{ctranspath,uni}/pt_files/<slide_id>.pt` plus patch `coords/` (`$FEATURES_ROOT` from `config/paths.env`, default `$SCRATCH/idl_shared/features` -- shared read-write with Simbiat).
- Re-submitting skips finished slides. Failed slides are printed as `FAILED` and are retried on the next submission.
- Sanity check when done: `ls $FEATURES_ROOT/uni/pt_files | wc -l` should be about 2,411 for the 5 original cohorts (more once LUAD/KIRC/UCEC slides are included).

## 4. Train the baselines

```bash
python wsi_pipeline/run_wsi_baselines.py --list          # task count = 2 encoders x N cohorts x 13 models
                                                          # N = however many lines are in config/cohorts.txt
sbatch --account="$SLURM_ACCOUNT" --array=13-25 wsi_pipeline/slurm/train_wsi.sbatch  # a small subset first, as a check
sbatch --account="$SLURM_ACCOUNT" --array=0-207%20 wsi_pipeline/slurm/train_wsi.sbatch  # everything, 20 at a time (adjust 207 to match --list)
```
- Models: ABMIL, AMISL, TransMIL; each also with S-MLP late fusion (Cat, and KP = gated Kronecker); MCAT; SurvPath.
- MCAT and SurvPath run twice: `[released]` (row-position omics, which mismatch patients) and `[fixed]`.
- MOTCat is skipped because its model file is not in the release.
- Settings are the paper's: RAdam, lr 5e-4, wd 1e-3, batch 1, 4,096 training patches, all patches at test, DSS, 20 epochs.
- Each task copies its cohort's features to the node SSD (`$SLURM_TMPDIR`) before training.

## 5. Compare with Table 1

```bash
python wsi_pipeline/run_wsi_baselines.py --summarize
```
This prints one table per encoder (mean±std over 5 folds, paper value in brackets) and saves
`results/wsi_comparison_vs_paper_seed1_ep20.csv`.

## What was tested before handing this over
- CTransPath weights: identical outputs to the original checkpoint. UNI architecture: correct 1024-d output.
- Extraction on a real TCGA-STAD slide: the tissue mask was inspected visually; outputs are [N,768] and [N,1024] float32.
- Every model in the task list trained end to end (1 fold, 1 epoch, CPU, placeholder features) at 768 and 1024 dims,
  except the KP (bilinear) variants. Those need a GPU because the released `BilinearFusion` uses `torch.cuda.FloatTensor`.
- The alignment fix: 0/70 BLCA val patients get their own omics as released; 70/70 with `--fix_omics_alignment`.
