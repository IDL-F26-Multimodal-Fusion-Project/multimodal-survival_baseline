# CLAUDE.md: rules for Claude Code in this repo

## Project
IDL 11-785 team project: overall-survival prediction for TCGA LUAD, KIRC, UCEC from
diagnostic slides (frozen UNI tile features), RNA-seq (50 Hallmark pathway tokens) and
clinical data, built on SurvPath. Hospital-held-out 5-fold CV; CPTAC external test. Due
Dec 5, 2026. Team: Samuel and Simbiat (Narval), Goodness and Peter (off-cluster, submit
work via jobs/).

## Git
- One branch per task (`<name>/<task>`); never commit to main; never force-push or
  rewrite history.
- Commit messages contain only the author's message: no Co-Authored-By, no "Generated
  with", no AI attribution. Never change git identity.
- Never commit slides, features (.pt/.h5/.npy), checkpoints, logs, tokens,
  config/paths.env, or files over 5 MB (files under datasets_csv/ may be up to 25 MB).

## Narval
- Always `source scripts/narval/env.sh` first.
- Login nodes: editing, git, downloads, light checks only. GPU work:
  `sbatch slurm/gpu.sbatch <script> <args>` (it already runs python) or `srun` with
  explicit resources. Compute nodes have no internet; HF_HUB_OFFLINE=1.
- Scratch is near its file-count limit: one output file per slide, never per tile.
- Compute nodes are down Oct 27 05:00 to Oct 30 17:00 Eastern (11:00 to 23:00 Kigali).
  Jobs that cannot finish before then wait in the queue.
- Show me any command you are unsure about. Report uncertainty as an open question;
  never guess a value.

## Every main.py run on LUAD/KIRC/UCEC must use
```
--label_col survival_months  --encoding_dim 1024  --bag_loss nll_surv  --which_splits 5foldcv --split_dir splits
```
(defaults are DSS, 768 and "ce"; DSS crashes for LUAD/KIRC). Templates:
`scripts/survpath.sh`, `scripts/abmil.sh`.

## Data conventions
censorship = 1 - event (0 = death observed); survival months = days / 30 (TCGA-CDR);
case_id = first 12 chars of the barcode; site = chars 6-7. Folds:
`splits/5foldcv/tcga_<c>/splits_{0..4}.csv` (train, val columns of case_id), whole
hospitals per fold. Random folds: `splits/5foldcv_random/`. Patient table:
`manifests/patient_table_v1.csv`.

## Paths (from config/paths.env)
Slides `/scratch/sadeniji/tcga_<c>/slides` · features
`/scratch/sadeniji/idl_shared/features/<encoder>/pt_files/<slide stem>.pt`
([N, 1024] float tensor) · exports `/scratch/sadeniji/idl_exports/` · slide pipeline
`wsi_pipeline/tile_embed/embed_slides.py`.

## Read first when relevant
`docs/patient_join.md`, `docs/cptac_access.md`, `docs/narval_access.md`,
`docs/data_dictionary.md`, `jobs/README.md`.
