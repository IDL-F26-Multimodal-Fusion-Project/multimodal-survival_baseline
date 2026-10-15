# Phase 1 Audit — Multimodal Survival Baseline (Narval)

Date: 2026-10-15. Read-only audit. No files modified, no jobs submitted, no downloads or pip installs performed.
Scope: repo `~/idlf26_project/multimodal-survival_baseline`, `~/scratch`, `~/hf_cache`, `~/envs`, `~/bin`, `~/projects`, `~/nearline`.
Target cohorts for this project: **LUAD, KIRC, UCEC**. Cohorts BLCA/BRCA/COADREAD/HNSC/STAD also present on the system — these are the **original SurvPath paper's 5 cohorts**, already fully set up as a separate reproduction effort (not our 3 target cohorts, but a reusable, working reference implementation).

---

## 1. Repo structure, git state, implemented stages

**Git**: branch `main`, tracks `origin/main` (GitHub `IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline`), working tree clean, no uncommitted changes. Last 10 commits:
```
63a988a updated with scripts to download to Narval
537eb20 Add WSI reproduction pipeline
882ba72 Update
83bffaf Add Narval (A100) Slurm job and env setup for omics baselines
f915eb2 Add omics baseline runner and fix CPU/Windows run issues
05e1ce8 Add project gitignore and README header
3f73ddd Update process_args.py
fe4a97b cleaning
6a932cc Update README.md
9fd0941 Update README.md
```

**Top-level scripts**
| File | Purpose |
|---|---|
| `main.py` | SurvPath/MCAT/ABMIL/etc. training entrypoint; runs the 5-fold CV loop and writes `summary.csv` |
| `make_manifest.py` | Legacy: GDC manifest for the exact slides listed in an existing `datasets_csv/metadata/tcga_<cohort>.csv` (slides only, single cohort) |
| `make_project_manifests.py` | Current: builds GDC manifests for a whole TCGA project (`TCGA-<COHORT>`), both diagnostic slides and STAR-Counts RNA — this is what built LUAD/KIRC/UCEC manifests |
| `download_all.sh` | Orchestrates manifest-building + `gdc-client` download for a cohort queue, resumable, one cohort at a time |
| `run_omics_baseline.py` | Reproduces SurvPath's RNA-only baselines (MLP/SNN/S-MLP) — **hardcoded to the 5 original cohorts** (`STUDIES = [brca, blca, coadread, hnsc, stad]`), not LUAD/KIRC/UCEC |
| `gdc_manifest_coadread.txt`, `missing_coadread.txt` (repo root) | Stale leftovers from an old `make_manifest.py` run; duplicated by `manifests/` and `wsi_pipeline/manifests/` |

**Folders**
| Folder | Purpose |
|---|---|
| `manifests/` | GDC manifests (slides + RNA) for blca, brca, hnsc, **kirc, luad, ucec**, stad (7 of 8 cohorts; coadread's manifest lives only at repo root / in `wsi_pipeline/manifests/`) |
| `datasets_csv/` | SurvPath's released clinical/metadata/pathway/RNA data — **only for the 5 original cohorts** (blca, brca, coadread, hnsc, stad). **No LUAD/KIRC/UCEC files exist here or anywhere else in the repo.** |
| `splits/5foldcv/` | Site-held-out 5-fold CV splits — **only for the same 5 original cohorts**. Verified below to be genuinely site-held-out. No LUAD/KIRC/UCEC splits exist. |
| `wsi_pipeline/` | Full WSI reproduction pipeline: manifests, slide download, CTransPath+UNI feature extraction, baseline training/summarize, SLURM templates, a detailed README. Targets the **5 original cohorts**, not our 3. Code fixes (`apply_wsi_fixes.py`) are already applied (33/33 edits present). Raw slides for this pipeline have **not** been downloaded (`~/scratch/tcga_wsi/{blca,brca,coadread,hnsc,stad}` exist but are empty). |
| `models/`, `utils/`, `datasets/`, `custom_optims/` | SurvPath model zoo (ABMIL, TransMIL, DeepMISL, MCAT, SurvPath(+Nyström), SNN/MLP omics) and training utils, with the WSI-pipeline CPU/dim fixes already applied |
| `scripts/` | Per-model shell wrappers (`survpath.sh`, `mcat_pathways.sh`, etc.) for the 5 original cohorts + `scripts/narval/` (environment setup, omics-baseline sbatch) |
| `slurm_logs/` | Only 3 old `.out` files (job 4499043, Oct 2), gitignored except its own `.gitignore` |
| `Claude outputs/` | Contains one pre-existing file, `run_omics_baselines.py` — byte-identical to repo-root `run_omics_baseline.py` (differs only by a trailing newline); stale duplicate |
| `support/` | `overview.png`, the SurvPath paper figure |

**Pipeline stages implemented vs. not, by stage:**
| Stage | 5 original cohorts | LUAD/KIRC/UCEC |
|---|---|---|
| Manifest building | ✅ done | ✅ done |
| Slide download | ✅ done (verified) | ✅ done (verified) |
| RNA download | n/a (reused SurvPath's released CSVs) | ✅ done (verified) |
| Tiling / feature extraction (CTransPath, UNI) | code exists, **not yet run** (no slides downloaded for it) | code exists but not wired to these cohorts; not run |
| Clinical/metadata CSV (joins slides+RNA+clinical) | ✅ done (released by SurvPath) | ❌ **does not exist** — biggest gap |
| Splits (site-held-out 5-fold) | ✅ done, verified | ❌ does not exist |
| Omics-only baseline training | ✅ already run (results in `~/scratch/survpath_results`) | ❌ not possible yet (no label/omics CSVs) |
| WSI/SurvPath training | code exists, not yet run (needs features) | not possible yet |

---

## 2. Slides per cohort (LUAD, KIRC, UCEC)

| Cohort | .svs files | Unique patients (barcode[:12]) | DX vs other | On-disk size | vs. manifest |
|---|---|---|---|---|---|
| LUAD | 541 | 478 | 541 DX / 0 other | 372 GiB | 0 missing, 0 extra |
| KIRC | 519 | 513 | 519 DX / 0 other | 432 GiB | 0 missing, 0 extra |
| UCEC | 566 | 505 | 566 DX / 0 other | 748 GiB | 0 missing, 0 extra |

All slides are Diagnostic Slides (consistent with `make_project_manifests.py`'s filter); no Tissue Slides are mixed in. Filename sets on disk match the corresponding `manifests/gdc_manifest_<cohort>_slides.txt` exactly (compared by filename; 0 on-disk-not-in-manifest and 0 in-manifest-not-on-disk for all three).

**Download logs** (`~/scratch/gdc_{luad,kirc,ucec}_slides.log`): zero occurrences of "error", "retry/retrying", or "fail" in any of the three logs; each ends with `Successfully downloaded: <N>` matching the on-disk count exactly (541/519/566). Clean downloads, no partial/`.tmp` files found.

Spot-checked slide headers (openslide, header only, no pixel data read — one per cohort):
- LUAD `TCGA-62-A46V...`: 80760×81794 px, 40x, 0.252 µm/px, 4 pyramid levels
- KIRC `TCGA-BP-5200...`: 112298×56430 px, 40x, 0.250 µm/px
- UCEC `TCGA-B5-A0JR...`: 99959×71714 px, 40x, 0.248 µm/px

All open cleanly; magnification/MPP metadata present as expected for TCGA diagnostic slides.

---

## 3. RNA-seq per cohort

| Cohort | .tsv files | vs. manifest |
|---|---|---|
| LUAD | 601 | 0 missing, 0 extra |
| KIRC | 614 | 0 missing, 0 extra |
| UCEC | 589 | 0 missing, 0 extra |

Format: standard GDC STAR-Counts (`*.rna_seq.augmented_star_gene_counts.tsv`, GENCODE v36 gene model; columns `gene_id, gene_name, gene_type, unstranded, stranded_first, stranded_second, tpm_unstranded, fpkm_unstranded, fpkm_uq_unstranded`, plus 4 summary rows for unmapped/multimapping/noFeature/ambiguous reads).

**Open question — sample types and patient counts are not locally derivable.** GDC RNA filenames are opaque UUIDs (e.g. `4f8b284e-...-star_gene_counts.tsv`) with no TCGA barcode in the filename or in the cached manifest (`manifests/gdc_manifest_*_rna.txt` only has `id, filename, md5, size, state` — no `cases.submitter_id` or sample-type field). Unlike slides, **there is no way from what's on disk today to tell how many unique patients the 601/614/589 RNA files represent, or how many are primary tumor (sample type `01`) vs. normal (`11`)**. This requires either a GDC "sample sheet" export (not present anywhere on the system) or a GDC API case-lookup — neither exists locally, and I did not query the API (out of scope for a read-only filesystem audit).

**Download logs** (`gdc_{luad,kirc,ucec}_rna.log`): zero errors/retries/failures in any log; each ends with `Successfully downloaded: <N>` matching the on-disk count exactly.

---

## 4. Clinical / survival data

`datasets_csv/clinical_data/` and `datasets_csv/metadata/` only have files for **blca, brca, coadread, hnsc, stad** (the 5 original SurvPath cohorts) — confirmed by an exhaustive repo-wide search for "luad"/"kirc"/"ucec" that returned nothing outside `manifests/`.

Example (`tcga_blca`, representative of all 5):
- `clinical_data/tcga_<c>_clinical.csv`: columns `case_id, stage, grade, subtype`. Row counts (patients): blca 413, brca 1108, coadread 1441, hnsc 530, stad 478.
- `metadata/tcga_<c>.csv`: columns `case_id, slide_id, age, site, survival_months, survival_months_dss, survival_months_pfi, censorship, censorship_dss, censorship_pfi, is_female, oncotree_code, train`. Row counts (slide-level): blca 423, brca 931, coadread 301, hnsc 414, stad 343.

**Censorship convention** (confirmed by reading `datasets/dataset_survival.py`): `censorship = 1 − event`, i.e. **`censorship == 0` means the event (death) occurred**, `censorship == 1` means the patient was censored (alive / lost to follow-up). Three endpoints are supported via `--label_col`: `survival_months` (OS, `censorship`), `survival_months_dss` (DSS, `censorship_dss`), `survival_months_pfi` (PFI, `censorship_pfi`). This matches SurvPath's released convention.

**For LUAD/KIRC/UCEC: no clinical or metadata CSV exists anywhere on the system.** This is the central Phase 1 gap — slides and RNA are fully downloaded and verified, but there is currently no file that assigns a case_id/survival_months/censorship label to any of them.

---

## 5. Existing patch-level features

Searched `~/scratch/tcga_wsi`, `~/scratch/survpath_results`, `~/scratch/tcga_{luad,kirc,ucec}`, and the whole repo for `.h5` files or `pt_files`-style feature directories: **none found**. `~/scratch/tcga_wsi/{blca,brca,coadread,hnsc,stad}` exist as directories but contain zero files — the raw-slide download for the WSI-reproduction pipeline (`wsi_pipeline/download_slides.sh`) has not been run yet, so feature extraction (which needs those slides) hasn't run either. `~/scratch/weights` is also empty (0 files).

**No patch embeddings exist anywhere for any cohort, encoder, or magnification.** This applies to both the 5-cohort reproduction and our 3 target cohorts.

---

## 6. Splits

`splits/5foldcv/tcga_{blca,brca,coadread,hnsc,stad}/splits_{0..4}.csv` — two columns, `train`/`val`, listing TCGA case IDs. Verified site-held-out by comparing tissue-source-site codes (barcode chars 6–7) between train and val per fold:

```
blca      fold TSS overlaps (train vs val): [0, 0, 0, 0, 0]
brca      fold TSS overlaps (train vs val): [0, 0, 0, 0, 0]
hnsc      fold TSS overlaps (train vs val): [0, 0, 0, 0, 0]
stad      fold TSS overlaps (train vs val): [0, 0, 0, 0, 0]
coadread  fold TSS overlaps (train vs val): [0, 0, 0, 0, 0]
```
Zero overlap in every fold for every cohort — these are genuinely hospital/site-held-out, not random. **No `splits/5foldcv/tcga_{luad,kirc,ucec}/` directories exist.**

---

## 7. Patient overlap per cohort (slides ∩ RNA ∩ clinical-with-survival)

**Not computable for LUAD/KIRC/UCEC with what's currently on disk**, for two independent reasons:
1. No clinical/survival file exists for these cohorts (section 4), so there is no "clinical-with-survival" set to intersect against.
2. RNA files carry no case/patient identity locally (section 3), so even a slides∩RNA intersection can't be done from local files alone.

What *can* be stated: slides give **478 (LUAD) / 513 (KIRC) / 505 (UCEC)** unique patients by barcode. Until a metadata/clinical CSV (with case_id ↔ slide_id ↔ RNA-file ↔ survival/censorship) is built for these 3 cohorts, overlap and death counts are open questions — this is exactly the "manifest joining slides/RNA/clinical" Phase 1 deliverable, and it is the top blocking gap.

For the 5 original cohorts this is already solved (SurvPath's released `metadata` CSVs already encode the join), and completed baseline runs exist (`~/scratch/survpath_results/omics_repro_seed1_ep20`) — not re-verified in detail here since it's a solved, non-blocking part of the system.

---

## 8. UNI weights

**Location**: `~/hf_cache/hub/models--MahmoodLab--uni` (HF cache, offline-cached). Snapshot `b55a5ec6...`; `pytorch_model.bin` resolves (via symlink) to a real 1,213,527,781-byte (1.13 GiB) blob — correctly sized for a ViT-L/16. `config.json` confirms `architecture: vit_large_patch16_224`, `num_features: 1024`. `~/scratch/weights` is empty — weights live only in `~/hf_cache`, nowhere else. CTransPath weights are also cached (`~/hf_cache/hub/models--1aurent--swin_tiny_patch4_window7_224.CTransPath`, 111 MB safetensors — correct size for Swin-T).

**Tested and confirmed working** — CPU, fully offline, in this session:
```bash
module load StdEnv/2023 python/3.11 scipy-stack
source ~/envs/survpath/bin/activate
export PYTHONPATH="/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcccore/scipy-stack/2026a/lib/python3.11/site-packages"
export HF_HOME="$HOME/hf_cache"
export HF_HUB_OFFLINE=1
python -c "
import torch, timm
model = timm.create_model('hf-hub:MahmoodLab/uni', pretrained=True,
                           init_values=1e-5, dynamic_img_size=True, num_classes=0)
model.eval()
x = torch.rand(1, 3, 224, 224)
with torch.inference_mode():
    out = model(x)
print(out.shape)          # torch.Size([1, 1024])
"
```
Result: output shape `(1, 1024)`, 303.35 M parameters, loads and runs in ~91 s on a CPU login node (cold start, no GPU). This exactly matches `wsi_pipeline/encoders.py`'s `build_encoder("uni")`.

---

## 9. Python environments

Two venvs exist: `~/envs/survpath` (the one referenced by every sbatch template and the WSI README) and `~/scratch/venv` (system-site-packages=true, essentially empty besides bare `torch`/`numpy`/`sklearn` — looks abandoned; **do not use**).

`~/envs/survpath` alone (Python 3.11.5, no system site-packages):
| Package | Status |
|---|---|
| torch | 2.14.1 ✅ |
| torchvision | 0.29.1 ✅ |
| timm | installed but **broken** — `ModuleNotFoundError: sympy` |
| openslide-python | 1.3.1 ✅ |
| huggingface_hub | 1.33.0 ✅ |
| scikit-learn, scikit-survival | installed but **broken** — missing `scipy` |
| pandas, scipy, sympy, h5py, cv2, lifelines | **not installed** |

So the venv **by itself cannot run this repo's code** (even `main.py`/`dataset_survival.py` need pandas). However, combined with cluster modules it becomes fully usable without installing anything:

```bash
module load StdEnv/2023 python/3.11 scipy-stack opencv/4.12.0 openslide/4.0.0
source ~/envs/survpath/bin/activate
export PYTHONPATH="/cvmfs/soft.computecanada.ca/easybuild/software/2023/x86-64-v3/Compiler/gcccore/scipy-stack/2026a/lib/python3.11/site-packages"
```
Verified with this combination: `pandas 3.0.0`, `scipy 1.17.0`, `sympy 1.14.0`, `scikit-learn 1.5.2`, `scikit-survival 0.23.0`, `timm 1.0.29` (now working), `torch 2.14.1`, `openslide 1.3.1`, `huggingface_hub 1.33.0`, and `cv2 4.12.0` (via the `opencv` module — this matches what `wsi_pipeline/slurm/extract_features.sbatch` already loads, so the training/extraction sbatch templates are internally consistent and should work as written).

`h5py` is **not** in the venv but **is** available as a module (`module load h5py`, several versions, e.g. 3.16.0) if ever needed — not currently imported by any script in this repo (features are stored as `.pt`, not `.h5`). `lifelines` is **not installed anywhere on the system and has no module** — also not currently imported by any script in this repo (survival metrics use `scikit-survival`). Neither is a blocker for the current codebase, but `lifelines` would need an actual `pip install` (not performed, per the no-install rule) if the team ever wants it.

**openslide opens real SVS files**: confirmed on one slide per cohort (LUAD/KIRC/UCEC, see section 2) — dimensions, magnification, and MPP all read correctly.

**Gap**: this exact module+venv+PYTHONPATH recipe is not written down anywhere in the repo (`scripts/narval/setup_env.sh` only installs torch/sklearn/sksurv/transformers/einops/x-transformers/nystrom-attention via `pip install --no-index`, and doesn't mention `scipy-stack`, `opencv`, or the `PYTHONPATH` trick needed to make `pandas`/`sympy`/`cv2` visible inside the venv). Simbiat (the only other Narval user on the team) would have to rediscover this.

---

## 10. Storage risk

`diskusage_report`:
| Filesystem | Space used/quota | Files used/quota |
|---|---|---|
| `/home` (sadeniji) | 40 GB / 50 GB (80%) | 331K / 500K (66%) |
| `/scratch` (sadeniji) | 12 TB / 20 TB (60%) | **876K / 1,000K (87.6%)** |
| `/project` (def-uanazodo-ab) | 704 GB / 1000 GB (70%) | **446K / 500K (89.2%)** |
| `/nearline` (def-uanazodo-ab) | 8.3 GB / 1000 GB | 37 / 5000 |
| `/nearline` (rpp-uanazodo) | 1.4 MB / 1000 GB | 55 / 5000 |

Both `/scratch` and `/project` are **closer to their file-count quota than their space quota** — worth flagging because feature extraction is exactly the kind of step that creates huge numbers of small files (one `.pt` + one coords `.npy` per slide, potentially per encoder). At ~2,400 slides for the 5-cohort reproduction alone, feature extraction could add tens of thousands of files; combined with the already-high file counts here (shared with unrelated coursework/other-project directories also living in `/scratch` and `/project`), file-count quota is a real risk before space runs out. `/nearline` is essentially unused and is the natural place to archive raw slides after features are extracted (per `wsi_pipeline/README.md`'s own note: "Once features exist you can delete the `.svs` files").

**60-day scratch purge — urgent.** Oldest file per TCGA folder in `~/scratch` (by mtime):
| Folder | Oldest file date | +60 days |
|---|---|---|
| tcga_coadread | 2026-10-03 20:40 | **2026-12-02** |
| tcga_luad | 2026-10-03 21:31 | **2026-12-02** |
| tcga_kirc | 2026-10-03 23:45 | **2026-12-02** |
| tcga_ucec | 2026-10-04 01:59 | **2026-12-03** |
| tcga_hnsc | 2026-10-04 05:09 | **2026-12-03** |
| tcga_brca | 2026-10-04 06:32 | **2026-12-03** |
| tcga_stad | 2026-10-04 09:45 | **2026-12-03** |
| tcga_blca | 2026-10-04 10:50 | **2026-12-03** |
| survpath_results (omics baseline, oldest file) | 2026-10-02 14:11 | **2026-12-01** |

**Every one of these is before Dec 5, 2026** — i.e., on current trajectory, all downloaded TCGA slide/RNA data for all 8 cohorts (≈1.55 TiB for LUAD/KIRC/UCEC alone) and the existing omics-baseline results would be auto-purged in the first days of December unless touched/re-accessed, or copied somewhere not subject to the 60-day policy (`/project` or `/nearline`), before then. I could not confirm from the filesystem whether Narval's purge is keyed on **mtime or atime** — if it's atime-based, simply reading the files (e.g., during feature extraction) resets the clock; if it's mtime-based, only a copy/rewrite would. This distinction should be confirmed against Alliance/Narval documentation rather than assumed.

---

## 11. Reusable vs. stale/duplicated

**Reusable, working, and verified in this audit:**
- `models/`, `utils/`, `datasets/`, `custom_optims/` — SurvPath codebase with the WSI-pipeline CPU/dim fixes already applied (33/33 edits present, `apply_wsi_fixes.py --check` reports nothing left to apply).
- `datasets_csv/`, `splits/`, `scripts/` for the 5 original cohorts — complete, splits confirmed genuinely site-held-out, and a baseline reproduction has already been run end-to-end (`~/scratch/survpath_results/omics_repro_seed1_ep20`, 286 result files).
- `manifests/` (repo root) — complete and byte-verified against disk for LUAD/KIRC/UCEC.
- `wsi_pipeline/` code (encoders, extraction, training, sbatch templates, README) — written, partially self-tested (per its own README), internally consistent with the module recipe discovered in section 9, but not yet run end-to-end (no slides downloaded yet for its 5 cohorts).
- The `~/envs/survpath` + `module load scipy-stack opencv openslide` + `PYTHONPATH` combination (section 9) — a previously-undocumented but fully working environment recipe, confirmed by direct testing.
- `~/hf_cache` UNI + CTransPath weights — cached, correctly sized, confirmed loadable offline.

**Stale / duplicated — safe candidates for later cleanup (not touched in this audit):**
- Repo-root `gdc_manifest_coadread.txt` / `missing_coadread.txt` — orphaned output of the legacy `make_manifest.py`, duplicated by `manifests/` and `wsi_pipeline/manifests/`.
- `"Claude outputs/run_omics_baselines.py"` — byte-identical (bar one trailing newline) to repo-root `run_omics_baseline.py`; looks like an earlier draft left behind.
- `~/scratch/weights` — empty, unused; actual weights live in `~/hf_cache`.
- `~/scratch/tcga_wsi/{blca,brca,coadread,hnsc,stad}` — empty placeholders; the slide download for the WSI pipeline was never started.
- `~/scratch/venv` — appears to be an abandoned, broken earlier environment attempt (system-site-packages=true but only has bare `torch`/`numpy`/`sklearn`, nothing else). Separate from the actively-used `~/envs/survpath`.

---

## Gaps vs. Phase 1 deliverables

| Deliverable | Status |
|---|---|
| All TCGA diagnostic slides present and verified | ✅ **Done** for LUAD/KIRC/UCEC — 541/519/566 slides, 0 missing vs. manifest, 0 download errors. RNA also fully downloaded and verified (601/614/589 files), though RNA patient identity isn't locally derivable yet (see below). |
| Manifest joining slides/RNA/clinical | ❌ **Not started.** No `datasets_csv/metadata` or `clinical_data` CSV exists for LUAD/KIRC/UCEC anywhere on the system. RNA files also carry no patient barcode locally (opaque GDC UUIDs) — a case-ID lookup (GDC sample sheet or API query) will be needed to join RNA to patients at all, independent of the clinical file. This is the single largest blocker. |
| Shared env | 🟡 **Mostly done, undocumented.** A working recipe exists (`~/envs/survpath` + `module load scipy-stack opencv openslide` + one `PYTHONPATH` export) and was confirmed to provide everything the current code needs — but it isn't written down in `scripts/narval/setup_env.sh` or the README, so Simbiat would have to rediscover it, and Goodness/Peter (off-cluster) need a different setup entirely. |
| Repo skeleton + SLURM templates | 🟡 **Done for the 5-cohort reproduction, not yet pointed at LUAD/KIRC/UCEC.** `wsi_pipeline/slurm/*.sbatch` and `scripts/narval/*.sbatch` are well-structured and resumable, but every path/cohort list in them targets blca/brca/coadread/hnsc/stad. |
| UNI usable offline | ✅ **Done and verified** — loads on CPU, `HF_HUB_OFFLINE=1`, correct 1024-dim output, weights present at correct size. |
| CPTAC not yet checked | ✅ **Confirmed not started** — zero references to CPTAC anywhere in the repo or scratch. |

---

## Recommended next 5 actions (priority order)

1. **Build the LUAD/KIRC/UCEC manifest-joining metadata.** This blocks everything else. Concretely: (a) get a GDC sample-sheet/case mapping for the 601/614/589 RNA files per cohort (currently opaque UUIDs) and for the 541/519/566 slides (already mappable via barcode), (b) pull clinical/survival fields (follow-up time, vital status) from GDC or TCGA clinical supplement, (c) assemble per-cohort `datasets_csv/metadata/tcga_{luad,kirc,ucec}.csv` and `clinical_data/tcga_{luad,kirc,ucec}_clinical.csv` in the same schema as the 5 existing cohorts (same `censorship = 1 − event` convention), (d) only then can slides∩RNA∩clinical overlap and death counts actually be computed.
2. **Write down the working environment recipe** from section 9 into `scripts/narval/setup_env.sh` and the README (the `module load scipy-stack opencv/4.12.0 openslide/4.0.0` + `PYTHONPATH` export), so Simbiat doesn't have to re-derive it, and note the separate path Goodness/Peter need off-cluster.
3. **Address the Dec 2026 scratch-purge risk now**, before more Phase 1 work accumulates on top of it: confirm whether Narval's 60-day purge is atime- or mtime-based, and either schedule a periodic touch/access or (better) copy the ~1.55 TiB of LUAD/KIRC/UCEC slide+RNA data (and the omics-baseline results) somewhere not subject to the policy — `/project` has only ~296 GB free so would need the raw slides moved to `/nearline` after feature extraction rather than kept in `/project` long-term.
4. **Generate pathway-token composition files for LUAD/KIRC/UCEC** (the equivalent of `datasets_csv/pathway_compositions/combine_comps.csv` + `metadata/combine_signatures.csv`), needed before SurvPath's pathway-token branch can run on these cohorts — can reuse the same Hallmarks/Reactome pathway definitions already in the repo, just re-filtered against each cohort's actual RNA gene coverage.
5. **Run the WSI feature-extraction pilot** (`sbatch --array=0 wsi_pipeline/slurm/extract_features.sbatch`) once slides for at least one cohort are confirmed-stable — this both produces the first real UNI/CTransPath features to validate the full pipeline end-to-end and starts "touching" scratch files, partially mitigating action #3 if the purge is atime-based.

---

## Open questions (flagged, not guessed)

- Is Narval's 60-day scratch purge based on **atime or mtime**? Determines whether reading files resets the clock.
- Is there a cached/exportable **GDC sample sheet** (case ↔ RNA-file ↔ sample-type mapping) anywhere, or does this need a fresh GDC API/portal query?
- Should the 5-cohort SurvPath reproduction (`wsi_pipeline/`) continue in parallel with LUAD/KIRC/UCEC, or is it purely a "warm-up/validation" exercise now that its omics-only baselines already match the paper reasonably well? This affects whether the Dec-2026 purge risk for `tcga_{blca,brca,coadread,hnsc,stad}` needs the same urgency as LUAD/KIRC/UCEC.
