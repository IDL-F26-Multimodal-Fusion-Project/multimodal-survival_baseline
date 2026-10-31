# Scratch / project file-count audit and cleanup plan — 2026-10-31

Read-only audit. No delete, tar, or move command was executed as part of writing this report.

## Status update (2026-10-31, later same day)

**Tier 1 has been executed**, with explicit approval, exactly as written in §4 below:

```bash
rm -rf /scratch/sadeniji/hw2p2/hw2p2_data/cls_data
rm -rf /scratch/sadeniji/hw2p2/hw2p2_data/ver_data
```

`diskusage_report` confirms the result: **scratch file count dropped from 942K to 412K / 1000K**,
matching the plan's projection (~412,254) almost exactly. Tiers 2–4 below are still proposals
only — nothing else has been run.

## 1. `diskusage_report`

| Space | Used / Quota | Files |
|---|---|---|
| `/home` (sadeniji) | 44 GB / 50 GB | 331K / 500K |
| `/scratch` (sadeniji) | 12 TB / 20 TB | **942K / 1000K** |
| `/project` (def-uanazodo-ab) | 727 GB / 1000 GB | **470K / 500K** |
| `/nearline` (def-uanazodo-ab) | 8.3 GB / 1000 GB | 37 / 5000 |
| `/nearline` (rpp-uanazodo) | 1.3 MB / 1000 GB | 55 / 5000 |

Both `/scratch` and `/project` are tight on **file count**, not space (`/scratch` is at 60% of its
space quota but 94% of its file-count quota; `/project` is at 73% of space but 94% of files) — so
the cleanup below targets file count, not bytes.

## 2. Top directories by file count

### `/scratch/sadeniji` (top 20, `cut -d/ -f1-6`)

| Files | Directory | Class |
|---:|---|---|
| 517,746 | `hw2p2/hw2p2_data/cls_data` | UNRELATED |
| 47,149 | `ct_rate_raw/dataset/train_fixed` | UNRELATED |
| 12,000 | `hw2p2/hw2p2_data/ver_data` | UNRELATED |
| 10,172 | `venv/lib/python3.11` | REGENERABLE |
| 8,714 | `envs/ictc/lib` | REGENERABLE |
| 4,824 | `idl_shared/features/ctranspath` | **NEEDED** |
| 3,232 | `idl_shared/features/uni` | **NEEDED** |
| 3,039 | `ct_rate_raw/dataset/valid_fixed` | UNRELATED |
| 1,756 | `venvs/idc/lib` | REGENERABLE (see note below) |
| 1,750 | `venvs/tools/lib` | REGENERABLE |
| 1,062 | `idl_shared/features/resnet50` | **NEEDED** |
| 826 | `Practicum_Main_Project/model_b/test` | UNRELATED |
| 826 | `Practicum_Main_Project/model_a/test` | UNRELATED |
| 229 | `malaria_fp_analysis/outputs/analysis_results` | UNRELATED |
| 172 | `Practicum_Main_Project/outputs/analysis_results` | UNRELATED |
| 130 | `outputs_preFIX_backup_20260824/analysis_results/phase_3` | UNRELATED (superseded backup) |
| 54 | `hw2p2/runs/runA` | UNRELATED |
| 52 | `malaria_fp_analysis/model_b/yolov8_results` | UNRELATED |
| 49 | `outputs_preFIX_backup_20260824/analysis_results/phase_2` | UNRELATED |
| 44 | `malaria_fp_analysis/outputs/model_a` | UNRELATED |

`hw2p2/hw2p2_data/cls_data` exceeds 50K files, so one level deeper (`-f1-7`):

| Files | Subdirectory |
|---:|---|
| 431,551 | `cls_data/train` |
| 43,098 | `cls_data/dev` |
| 43,097 | `cls_data/test` |

### Project-related directories not in the top-20 cut (checked directly, since the `-f1-6` cut
groups GDC downloads by per-sample UUID subfolder and hides their true aggregate size)

| Files | Directory | Class |
|---:|---|---|
| 1,163 | `tcga_luad/slides` | REGENERABLE (features already extracted for all 523 slides; see README note below) |
| 1,134 | `tcga_kirc/slides` | REGENERABLE |
| 1,161 | `tcga_ucec/slides` | REGENERABLE |
| 1,293 | `tcga_luad/rna` | **NEEDED** (still read directly by training) |
| 1,331 | `tcga_kirc/rna` | **NEEDED** |
| 1,564 | `tcga_ucec/rna` | **NEEDED** |

`wsi_pipeline/README.md` already says: "Once features exist you can delete the `.svs` files" —
UNI features exist for all three cohorts (514/513/561 slides respectively, per
`docs/features_status.md`), so the raw slides are a safe, already-anticipated deletion target,
not a repository-policy violation. Re-downloading would take ~1–2 days per the same README,
so this is lower priority than the unrelated data below and only worth doing if more headroom
is needed later.

### `/project/def-uanazodo-ab/sadeniji` (top 20, `cut -d/ -f1-6`)

| Files | Directory | Class |
|---:|---|---|
| 47,149 | `ctrate_features/train` | UNRELATED |
| 11,818 | `container_site/torch` | UNRELATED |
| 3,301 | `container_site/transformers` | UNRELATED |
| 3,093 | `container_site/sympy` | UNRELATED |
| 3,039 | `ctrate_features/valid` | UNRELATED |
| 2,923 | `container_site/pandas` | UNRELATED |
| 2,327 | `container_site/scipy` | UNRELATED |
| ... (35+ more `container_site/<package>` rows, each 10–1,573 files) | | UNRELATED |
| 826 | `malaria_data_backup/model_b_test` | UNRELATED |
| 826 | `malaria_data_backup/model_a_test` | UNRELATED |
| 239 | `ictc_archive/logs` | UNRELATED |
| 151 | `hf_cache/hub` | UNRELATED (caches `StanfordAIMI/GREEN-radllama2-7b`, `microsoft/BiomedVLP-CXR-BERT-general` — a different, radiology-report project, not this one) |

`ctrate_features` exceeds 50K files total (`train` 47,149 + `valid` 3,039 + misc = 50,194); one
level deeper shows it is a flat directory of individually-named `.pt` files
(`valid_9_a_1.pt`, `valid_9_a_2.pt`, ...) with no further structure to exploit.

`container_site/` (38,142 files total) is an exploded Apptainer/Singularity site-packages tree
(torch, transformers, scipy, etc. — the dependencies of a container image, one directory per
Python package) built for the same unrelated radiology-report project as `hf_cache` and
`ctrate_features` above. `containers/` itself (the `.sif` image files) is only 73 files and can
stay.

## 3. Classification summary

- **NEEDED**: this project's extracted features (`idl_shared/features/{ctranspath,uni,resnet50}`,
  9,118 files), RNA inputs for all three cohorts (4,188 files), splits, result summaries, exports
  (all small, not in the top-20 by file count).
- **REGENERABLE**: raw TCGA `.svs` slides for cohorts with features already extracted (3,458
  files, redownloadable from GDC per README, ~1–2 days); four orphaned/duplicate venvs
  (`venv/`, `envs/ictc/`, `venvs/idc/`, `venvs/tools/`, 22,392 files combined — trivially rebuilt
  with `pip install`, no need to archive first).
- **UNRELATED**: `hw2p2/hw2p2_data/` (coursework, 529,746 files — by far the single largest item
  on scratch, over half of all files there), `ct_rate_raw/` (50,188 files, a different
  radiology-CT project), old `Practicum_Main_Project`/`malaria_fp_analysis`/
  `outputs_preFIX_backup_20260824` outputs (2,382 files, small), and on `/project`:
  `ctrate_features/` (50,194), `container_site/` (38,142), `malaria_data_backup/` (1,652),
  `ictc_archive/` (239+), `hf_cache/` (151+) — all belonging to other coursework/personal
  projects, not this survival-prediction project.

## 4. Proposed cleanup (commands only — nothing run; awaiting approval)

### Scratch — Tier 1 (meets the <700K target on its own)

```bash
rm -rf /scratch/sadeniji/hw2p2/hw2p2_data/cls_data
rm -rf /scratch/sadeniji/hw2p2/hw2p2_data/ver_data
```
Removes 529,746 files. Expected scratch file count after: **942,000 − 529,746 ≈ 412,254** (well
under 700K). `UNRELATED`, so a straight delete per the task's classification rule, not
tar-then-delete — these are reproducible from the course's own data distribution if ever needed
again, and we are not the source of truth for that data.

### Scratch — Tier 2 (optional, more headroom; still UNRELATED)

```bash
rm -rf /scratch/sadeniji/ct_rate_raw
```
Removes ~50,188 files. Expected count after Tier 1 + 2: **≈362,066**.

```bash
rm -rf /scratch/sadeniji/Practicum_Main_Project/model_a/test
rm -rf /scratch/sadeniji/Practicum_Main_Project/model_b/test
rm -rf /scratch/sadeniji/malaria_fp_analysis/outputs
rm -rf /scratch/sadeniji/malaria_fp_analysis/model_b/yolov8_results
rm -rf /scratch/sadeniji/outputs_preFIX_backup_20260824
```
Removes ~2,382 more files. Expected count after Tiers 1–2: **≈359,684**.

### Scratch — Tier 3 (optional, REGENERABLE — orphaned venvs)

```bash
rm -rf /scratch/sadeniji/venv
rm -rf /scratch/sadeniji/envs/ictc
rm -rf /scratch/sadeniji/venvs/tools
# venvs/idc held back: it looks like the Imaging Data Commons tool used for CPTAC downloads
# (docs/cptac_access.md). Confirm it isn't about to be reused before deleting it.
```
Removes ~20,636 files (excludes `venvs/idc`, 1,756 files, pending confirmation). Rebuild with
`virtualenv --no-download` + the same `pip install` pattern as `scripts/narval/setup_env.sh`,
if any of these turn out to still be needed.

### Scratch — Tier 4 (optional, REGENERABLE — raw slides, only if more headroom is ever needed)

```bash
# Per cohort, once no further re-extraction is planned with a different encoder:
tar -cf /scratch/sadeniji/tcga_luad_slides_archive_$(date +%Y%m%d).tar -C /scratch/sadeniji/tcga_luad slides \
  && rm -rf /scratch/sadeniji/tcga_luad/slides
tar -cf /scratch/sadeniji/tcga_kirc_slides_archive_$(date +%Y%m%d).tar -C /scratch/sadeniji/tcga_kirc slides \
  && rm -rf /scratch/sadeniji/tcga_kirc/slides
tar -cf /scratch/sadeniji/tcga_ucec_slides_archive_$(date +%Y%m%d).tar -C /scratch/sadeniji/tcga_ucec slides \
  && rm -rf /scratch/sadeniji/tcga_ucec/slides
```
Tar-then-delete (not a plain delete) because this is the project's own primary data, not someone
else's reproducible course material — keeping a single-file offline archive per cohort is safer
than relying on a 1–2 day GDC re-download. Net file-count saving is small (3,458 → 3 files,
~3,455 fewer) relative to Tiers 1–3, so this is the lowest-priority tier and only worth doing if
scratch creeps back up later (e.g. once CPTAC slides start landing).

**Recommendation: run Tier 1 only for now.** It alone brings scratch from 942K to ~412K files,
comfortably under the 700K target, without touching anything that needs a judgment call
(the course data is unambiguously unrelated; nothing from this project is touched).

### Project (`/project/def-uanazodo-ab/sadeniji`) — optional, no numeric target was given, but it
is also at 94% of its file-count quota

```bash
rm -rf /project/def-uanazodo-ab/sadeniji/ctrate_features
rm -rf /project/def-uanazodo-ab/sadeniji/container_site
rm -rf /project/def-uanazodo-ab/sadeniji/malaria_data_backup
rm -rf /project/def-uanazodo-ab/sadeniji/ictc_archive
rm -rf /project/def-uanazodo-ab/sadeniji/hf_cache
```
Removes ~90,000+ files (47,149 + 3,039 + 38,142 + 1,652 + 239 + 151, plus remainder of
`ctrate_features` beyond train/valid). Expected project count after: **≈380,000**. All of this
belongs to a different (radiology-report) project, not the TCGA survival-prediction work — none
of it is referenced anywhere in this repo.

## 5. Open questions

1. Is `venvs/idc` (the Imaging Data Commons tool venv) still needed for the upcoming CPTAC
   download, or can it be rebuilt fresh when that starts? Held back from Tier 3 pending an
   answer rather than guessed.
2. `outputs_preFIX_backup_20260824` looks like a superseded backup (the "preFIX" naming implies
   a since-fixed pipeline bug) from an unrelated project — confirm it's safe to delete outright
   rather than archive, since it wasn't obvious from the directory name alone whether anything in
   it is still referenced.
3. No numeric target was given for `/project`; the Tier-listed commands there are offered for
   completeness since that quota is equally tight (94% of files), not because the task required
   a plan for it.
