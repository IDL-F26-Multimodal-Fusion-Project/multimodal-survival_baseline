# Narval status audit — 2026-10-28

Read-only audit. Nothing was modified, committed, pushed, or submitted as part of this report.

## 1. Git state

Only one worktree/clone exists under `~/idlf26_project/` now (the `repro` and `survpath-luad`
worktrees were removed and their branches deleted earlier today):

```
/home/sadeniji/idlf26_project/multimodal-survival_baseline  dbe3d0e [main]
```

- Branch: `main`, at `dbe3d0e` (merge of PR #14), tracking `origin/main`.
- `git rev-list --left-right --count main...origin/main` → `0  0` — fully in sync, nothing to
  push, nothing to pull.
- Uncommitted: one untracked file, `Artefacts Outputs/review_goodness_slide-pipeline_2026-10-21.md`
  (pre-existing scratch report from an earlier task, intentionally never committed).
- No other local branches exist (all merged branches were deleted earlier today).

**Nothing done-but-not-on-GitHub.** Everything that was ever pushed is merged into `main`, and
`main` is current.

## 2. Results (`/scratch/sadeniji/survpath_results/`, symlinked as `results/`)

Three run folders:

### `omics_repro_seed1_ep20/` (older, 2026-10-02)
Omics-only ablations (SNN / MLP-per-pathway / combined) on the paper's 5 cohorts (BLCA, BRCA,
COADREAD, HNSC, STAD), CTransPath-dim (768), DSS label, 1 fold each (not 5-fold CV) — these look
like single-fold scoping runs, not the full CV. `comparison_vs_paper.csv` present at the top
level.

### `repro_survpath/` (2026-10-23, from `samuel/repro-survpath`)
SurvPath, CTransPath features (dim 768), `survival_months_dss`, 20 epochs, full 5-fold CV —
**all 5 cohorts × 5 folds = 25/25 folds finished** (each fold dir has a `summary_partial_*.csv`
and a full checkpoint):

| Cohort | Folds finished | Last modified |
|---|---|---|
| BLCA | 5/5 | 2026-10-23 14:37 |
| BRCA | 5/5 | 2026-10-23 14:37-ish (same run) |
| COADREAD | 5/5 | 2026-10-23 15:51 |
| HNSC | 5/5 | 2026-10-23 14:37-ish |
| STAD | 5/5 | 2026-10-23 15:51 |

Plus `summary_vs_paper.csv` (final comparison table) and a `smoke/` 1-epoch test folder. This
matches the two commits on that branch ("Reproduce SurvPath Table 1 on BLCA, BRCA, COADREAD,
HNSC, STAD" and the COADREAD CTransPath re-verification).

### `survpath_luad/` (2026-10-22, Simbiat's `simbiat/luad-survpath-abmil-results`)
Only a `smoke/` folder with a 1-epoch SurvPath/UNI run on LUAD (1 fold). **No full 5-fold LUAD
SurvPath/ABMIL run folder exists under this results tree** — despite PR #13's commit message
("Run SurvPath and ABMIL on LUAD, 5 site-held-out folds, rpp-uanazodo"), only the smoke test's
output is present on disk here. (The real run's output may live elsewhere, e.g. not yet synced,
already archived/moved, or written under a different results path — worth asking Simbiat.)

### Specific questions asked
- **ABMIL or SurvPath on KIRC or UCEC**: none found anywhere in `survpath_results/` — no `kirc`
  or `ucec` folder names anywhere in the tree.
- **ABMIL with ResNet-50 features on LUAD (ablation iv)**: none found — no `resnet` folder names
  anywhere in the results tree (ResNet-50 *features* do exist on disk, see §4, but no training
  run has consumed them yet).
- **Random-fold (`splits/5foldcv_random`) runs**: the split files exist (`splits/5foldcv_random/tcga_luad/`,
  `splits/5foldcv_random/tcga_kirc/`), but no results folder anywhere references "random" — no
  run has used them yet.
- **Cox runs**: no results folder matches "cox" (the only "cox" hits on the whole filesystem are
  unrelated other-user home dirs and `jobs/2026-10-15_peter_cox_baseline_blca/`, which is a job
  *script* folder in the repo, not a results folder — not checked further since results would
  live under `/scratch`, not here).

## 3. Access to Simbiat's (joyinola) results

`ls /scratch/joyinola/idl_results` → `Permission denied`.
`ls /scratch/joyinola/` → `Permission denied` (can't even list the home dir).

**No access.** (Consistent with the project's standing ACL policy of not requesting broad
access to other users' home/scratch folders — this was a read attempt only, no ACL changes were
made.)

## 4. Features (`/scratch/sadeniji/idl_shared/features/`)

| Encoder | `.pt` files |
|---|---:|
| ctranspath | 2,413 |
| resnet50 | 531 |
| uni | 1,616 |

(ctranspath's 2,413 matches the README's "~2,411 for the 5 original cohorts" sanity check,
plus a couple extra from LUAD/KIRC/UCEC or re-verification work. resnet50's 531 and uni's 1,616
are below the LUAD/KIRC/UCEC totals reported in `docs/extraction_plan.md` — 514+513+561=1,588 for
uni there were counted as "unique slides with valid output", so 1,616 here likely also folds in
the repro-survpath smoke-test LUAD features; not independently reconciled further, flagging as
an open question rather than guessing why the counts don't match exactly.)

## 5. Exports (`/scratch/sadeniji/idl_exports/`)

Only one subfolder exists: `v1/` — 9 files, 90 MB total.

**No `v2` with pooled embeddings and no `luad_subset50` exist.**

## 6. CPTAC

`/scratch/sadeniji/cptac/` **does not exist** — no CPTAC download has happened yet.
No `gdc`/`idc`/download process found in `ps -u sadeniji`. No active `tmux` session
(`tmux ls` → "error connecting ... No such file or directory", i.e. no tmux server running at
all for this user right now).

## 7. Queue and recent jobs

`squeue -u sadeniji` → **empty, nothing queued or running.**

`sacct -u sadeniji -S 2026-10-23` → 353 job steps total since Oct 23. Summarized by job name
(batch/extern container rows excluded), most relevant to this project:

| Job name | Count | State |
|---|---:|---|
| brca-ctranspath | 38 | COMPLETED |
| hnsc-ctranspath | 17 | COMPLETED |
| blca-ctranspath | 17 | COMPLETED |
| stad-ctranspath | 14 | COMPLETED |
| coadread-ctranspath | 12 | COMPLETED |
| repro-{blca,brca,coadread,hnsc,stad}-f{0-4} | 25 (1 each) | COMPLETED |
| verify-{blca,brca,coadread,hnsc,stad}-ctp | 5 (1 each) | COMPLETED |
| verify-coadread-ctp | 2 | COMPLETED |
| repro-smoke | 2 | COMPLETED, 2 FAILED |
| ctp-a3 | 2 | COMPLETED, 4 FAILED, 1 CANCELLED |
| gpu-test.sh | 1 | COMPLETED |
| wrap | 1 | COMPLETED |
| hw3p2-* (unrelated coursework, not this project) | 15 | COMPLETED |

No currently-pending or currently-running jobs; no failures left unexplained beyond the
already-closed `ctp-a3`/`repro-smoke` retries from the repro-survpath feature-extraction phase
(all cohorts ended up with COMPLETED CTransPath verify jobs, so those failures were transient
and retried successfully).

## 8. Disk usage (`diskusage_report`)

| Space | Used / Quota | Files |
|---|---|---|
| `/home` (sadeniji) | 44 GB / 50 GB | 331K / 500K |
| `/scratch` (sadeniji) | 12 TB / 20 TB | 942K / 1,000K |
| `/project` (def-uanazodo-ab) | 727 GB / 1,000 GB | 470K / 500K |
| `/nearline` (rpp-uanazodo) | 1.3 MB / 1,000 GB | 55 / 5,000 |
| `/nearline` (def-uanazodo-ab) | 8.3 GB / 1,000 GB | 37 / 5,000 |

**Scratch file count is at 94.2% of the 1,000K file-count limit** (942K/1,000K) — this is the
tightest constraint by far, worth flagging to the team before any more large extraction runs
(e.g. CPTAC), consistent with CLAUDE.md's "one output file per slide, never per tile" rule.
`/home` is at 66% of its quota; `/project` at 73% of its space quota and 94% of its file-count
quota (470K/500K) — also close to its limit.
