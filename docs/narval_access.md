# Giving Simbiat read access to Samuel's Narval data

Samuel's downloaded slides, RNA files and features live under his own `/scratch` and
`/project` space (`drwx------`, private by default). Cloning the repo does not give
Simbiat access to any of it -- that's a separate step, below.

## Current grants (as of 2026-10-21)

Every folder this project actually uses on `/scratch/sadeniji`, and nothing else.
`joyinola` (Simbiat) is already a member of the `def-uanazodo-ab` group, so `/project`
needed no change -- there's no dedicated project-space folder for this project anyway
(data lives on scratch; see `config/paths.env`).

| Path | Access | What it's for |
|---|---|---|
| `/scratch/sadeniji` | `--x` (traversal only) | lets `joyinola` reach anything granted below |
| `tcga_luad/`, `tcga_kirc/`, `tcga_ucec/` | read (`rX` + default) | our 3 target cohorts: slides + RNA |
| `tcga_blca/`, `tcga_brca/`, `tcga_coadread/`, `tcga_hnsc/`, `tcga_stad/` | read (`rX` + default) | SurvPath 5-cohort reproduction: slides |
| `tcga_wsi/` | read (`rX` + default) | WSI-reproduction pipeline's slide root (empty until `wsi_pipeline/download_slides.sh` runs) |
| `survpath_results/` (= the repo's `results` symlink target) | read (`rX` + default) | training results |
| `cptac_test/` | read (`rX` + default) | 6 CPTAC DICOM test slides from the access check |
| `tcga_cdr_cache/` | read (`rX` + default) | cached TCGA-CDR source file |
| `data_prep_cache/` | read (`rX` + default) | cached intermediate RNA matrices (regenerable, saves a re-read) |
| `gdc_*.log` (10 files) | read (`r`) | GDC download logs, one per cohort/data-type |
| `idl_exports/` | read-write (`rwX` + default for both `joyinola` and `sadeniji`) | off-cluster export folder for Goodness/Peter |
| `idl_shared/` (incl. `idl_shared/features/` = `FEATURES_ROOT`, since 2026-10-22) | read-write (`rwX` + default for both) | general shared working folder; extracted patch features now live here too, under the existing grant -- no separate ACL needed |

`survpath_features/` was the old `FEATURES_ROOT` location (moved to `idl_shared/features/`
on 2026-10-22, see `config/paths.example.env`). It was empty when the grant below was
made and is now unused -- its read-write grant from that date is still in place but
pointless; fine to leave (nothing writes there anymore) or remove with
`setfacl -R -x u:joyinola "$SCRATCH/survpath_features"` next time you're touching ACLs.

**Deliberately not granted:** `$HOME` and anything in it (repo clone, `~/envs`,
`~/hf_cache` -- UNI's license requires each person to register separately, `~/.ssh`,
`~/bin`); `$SCRATCH/venvs/idc` and `$SCRATCH/venvs/tools` (throwaway tool environments
-- Simbiat rebuilds her own per the scripts' own setup instructions, same pattern as
`envs`/`venv` generally); anything from other work (`ictc*`, `smoke_checkpoints*`,
`ct_rate*`, `ct_clip_src`, `hw2p2`, `malaria_fp_analysis`, `Practicum_Main_Project`,
`yolov12`, `Notebooks`, `outputs_preFIX_backup*`, `diagnostic_results`, `nltk_data`,
bare `envs`/`venv`, `logs`); `weights/` (empty, unreferenced by any config path).

**Test commands for Simbiat**, to confirm the grants actually work from her account
(use the direct `/scratch/sadeniji/...` path, not `~sadeniji/...` -- that would route
through Samuel's home directory, which is never granted):
```bash
ls /scratch/sadeniji/tcga_luad                          # read: should list slide/rna subfolders
touch /scratch/sadeniji/idl_shared/simbiat_test.txt     # write: should succeed
```

**These commands are not run as part of any automated setup. Samuel runs them himself,
once, after replacing the placeholders.**

## Option A: ACLs on Samuel's existing folders (quicker, no data movement)

Replace `<SIMBIAT_USER>` with Simbiat's actual Narval username (`whoami` run as her, or
ask the Alliance support desk) and `<FOLDER>` with each folder to share
(e.g. `tcga_luad`, `tcga_kirc`, `tcga_ucec`, `idl_shared`, `survpath_results`).

```bash
# 1. Let Simbiat traverse into $SCRATCH/sadeniji itself (execute-only: she still can't
#    list or read anything directly inside it, only pass through to what's granted below).
setfacl -m u:<SIMBIAT_USER>:--x "$SCRATCH"

# 2. Grant read + traverse on one folder, recursively (r = read file contents / list a
#    directory, X = execute only on directories, so she can walk into subfolders).
setfacl -R -m u:<SIMBIAT_USER>:rX "$SCRATCH/<FOLDER>"

# 3. Make that grant apply to files added later too (a "default" ACL), not just what
#    exists right now -- important since slides/features keep arriving.
setfacl -R -d -m u:<SIMBIAT_USER>:rX "$SCRATCH/<FOLDER>"

# 4. Check it worked (run as Samuel or ask Simbiat to run it herself against the path):
getfacl "$SCRATCH/<FOLDER>"
```

Repeat step 2-3 for each folder Simbiat needs (`tcga_luad`, `tcga_kirc`, `tcga_ucec`,
`idl_shared` (covers features), `survpath_results`, and `$HOME/hf_cache` if she needs
the cached weights directly rather than re-downloading them).

To revoke later: `setfacl -R -x u:<SIMBIAT_USER> "$SCRATCH/<FOLDER>"` (and the matching
`-d -x` for the default ACL).

## Option B: move shared data to `/project` instead

`/project/def-uanazodo-ab` is already a shared group space (both Samuel and Simbiat are
in `def-uanazodo-ab`) -- anything placed there under a shared subfolder (not either
person's private per-user folder) is readable by the whole group without any ACL step.
Better for data meant to stay shared long-term (e.g. the eventual LUAD/KIRC/UCEC
metadata/clinical CSVs, once built), worse for the raw slides specifically:
`/project`'s quota (704 GB / 1000 GB used already, see the Phase 1 audit) has much less
headroom than `/scratch` for ~1.55 TiB of slide data.

A reasonable split: keep raw slides and features on Samuel's `/scratch` (Option A, ACLs),
but put small, frequently-touched shared files -- metadata/clinical CSVs, splits, job
results -- in a shared `/project/def-uanazodo-ab/` subfolder both of you create and use
instead of either person's private subfolder there.

## Which to use

Option A for anything large (slides, features) that only needs read access from one
other person. Option B for anything small that the whole team (including, later, anyone
else added to the allocation) should be able to write to, not just read.
