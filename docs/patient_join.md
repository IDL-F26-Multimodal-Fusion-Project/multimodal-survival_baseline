# Patient join, Hallmark gene input, and export (Phase 1)

*Built 2026-10-19. Re-runnable: `source scripts/narval/env.sh && bash scripts/data_prep/build_all.sh`
(step 03 needs a separate throwaway venv first -- see `scripts/data_prep/03_fetch_tcga_cdr.py`'s header).*

## What this does

Joins TCGA-LUAD/KIRC/UCEC patients across three independently-downloaded sources
(slides on disk, RNA-seq files on disk, TCGA-CDR survival/clinical from GDC) into one
frozen patient table, builds the Hallmark-pathway (and combine) gene-expression input
in this repo's existing format with QC, and assembles a small export for Goodness and
Peter. See `scripts/data_prep/` for the actual code; this doc is the summary and the
review checklist.

## Per-cohort summary

| Cohort | Slides | Slide patients | RNA files | Primary-tumor RNA (files / patients) | Duplicates resolved | Survival patients | **Final cohort** | **Deaths** | Censoring rate | Sites |
|---|---|---|---|---|---|---|---|---|---|---|
| LUAD | 541 | 478 | 601 | 540 / 517 | 12 | 509 | **461** | **162** | 0.649 | 33 |
| KIRC | 519 | 513 | 614 | 541 / 533 | 4 | 535 | **508** | **169** | 0.667 | 18 |
| UCEC | 566 | 505 | 589 | 553 / 545 | 4 | 546 | **501** | **81** | 0.838 | 30 |

"Final cohort" = has >=1 primary-tumor slide AND a chosen primary-tumor RNA file AND
valid OS survival (OS and OS.time both present, time > 0). "Duplicates resolved" =
patients with more than one primary-tumor RNA file, resolved by the fixed rule in
`scripts/data_prep/common.py::pick_best_primary_tumor_file` (vial A over B, then the
latest numeric plate when every tied plate id is numeric, then most mapped reads) --
every one is logged in `manifests/rna_duplicate_resolution_log.csv` for review.

## Patients and deaths per site (top 10, final cohort only)

**LUAD** (33 sites total)

| Site | Patients | Deaths |
|---|---|---|
| 55 | 91 | 27 |
| 44 | 44 | 9 |
| 86 | 33 | 9 |
| 05 | 31 | 8 |
| 78 | 31 | 24 |
| 49 | 28 | 16 |
| 97 | 22 | 1 |
| MP | 18 | 16 |
| 50 | 18 | 13 |
| 69 | 15 | 0 |

**KIRC** (18 sites total)

| Site | Patients | Deaths |
|---|---|---|
| BP | 139 | 38 |
| B0 | 105 | 70 |
| CJ | 69 | 26 |
| A3 | 49 | 7 |
| CZ | 40 | 17 |
| B8 | 33 | 1 |
| AK | 24 | 3 |
| B2 | 12 | 2 |
| DV | 12 | 2 |
| B4 | 9 | 0 |

**UCEC** (30 sites total)

| Site | Patients | Deaths |
|---|---|---|
| D1 | 78 | 10 |
| B5 | 59 | 8 |
| A5 | 45 | 6 |
| AP | 44 | 12 |
| BG | 43 | 3 |
| EY | 40 | 11 |
| AX | 35 | 3 |
| AJ | 33 | 7 |
| BS | 25 | 4 |
| EO | 22 | 1 |

KIRC's two largest sites (BP, B0) together hold 48% of the cohort -- worth keeping in
mind when Peter builds site-held-out folds; a 5-fold split will need to break up at
least one of these two large sites across folds rather than holding either out whole,
or some folds will be very small.

## Methodology notes (what was confirmed, not assumed)

- **Source for survival/clinical**: TCGA-CDR (Liu et al., *Cell* 2018),
  `TCGA-CDR-SupplementalTableS1.xlsx`, fetched from GDC's publication page
  (`https://gdc.cancer.gov/about-data/publications/PanCan-Clinical-2018`) at a verified
  UUID, md5-checked against the server's own header on every download.
- **Days -> months factor**: confirmed as exactly `days / 30` by matching 359 existing
  BLCA patients' `OS.time`/`DSS.time`/`PFI.time` from this same TCGA-CDR table against
  this repo's already-committed `survival_months`/`_dss`/`_pfi` -- every value matched
  to float precision (max difference ~1e-14), not approximately. The same check also
  confirmed `censorship = 1 - event` for all three endpoints, `age` = CDR's
  `age_at_initial_pathologic_diagnosis` directly, and `is_female` = (`gender` ==
  `"FEMALE"`) -- all exact matches across all 359 patients, for OS, DSS, and PFI alike.
- **Stage**: `ajcc_pathologic_tumor_stage` when present, else `clinical_stage` (TCGA-CDR
  stages LUAD/KIRC with AJCC and UCEC with FIGO under the `clinical_stage` column
  instead -- confirmed directly: UCEC's `ajcc_pathologic_tumor_stage` is
  `"[Not Applicable]"` for all 548 CDR patients, while its `clinical_stage` has real
  FIGO-style values).
- **Grade**: LUAD's `histological_grade` is `"[Not Available]"` for all 522 CDR
  patients -- confirmed, not invented; LUAD's `grade` column is `NA` throughout, as
  the task anticipated.
- **Subtype**: TCGA-CDR has no generic "subtype" field (blca's existing `subtype`
  column just repeats the cohort code, `"BLCA"` -- not a real distinguishing subtype);
  per the task's instruction, `subtype` is `NA` for all three new cohorts rather than
  duplicating `oncotree_code` into it.
- **RNA pipeline match**: all of LUAD/KIRC/UCEC's RNA files report `# gene-model:
  GENCODE v36` in their own header, the same as the existing cohorts. The GDC
  `analysis.workflow_type` is `"STAR - Counts"` for all of them too. (Not checked:
  whether the exact pipeline `workflow_version` hash matches the original cohorts' --
  GDC doesn't expose that as something meaningfully comparable across the files
  actually on disk here, and it didn't matter in practice: the empirical column-overlap
  check below found a 100% match for every Hallmark gene.)
- **Sample QC**: RNA kept to `sample_type == "Primary Tumor"` only (drops normal,
  recurrent, metastatic, etc.). Slides kept to barcode sample-type code `01` only,
  matching the existing BLCA metadata's own convention exactly (423/423 of its slides
  are code `01`, confirmed before writing any new code to follow that rule).

## Hallmark gene coverage

**Hallmarks (the primary deliverable): 4241/4241 genes present for all three cohorts --
0 missing, every one of the 50 pathways has every gene blca's own hallmarks matrix
has.** No NaN-filling was ever needed for this file.

**Combine (331 pathways, the secondary "other option"): 4930/4999 of blca's columns
present (69 missing, identical list across all three cohorts -- a gene-naming issue,
not a per-cohort data gap). No pathway ends up with zero genes present** (worst case:
most pathways keep the large majority of their genes; see
`manifests/pathway_coverage_report.csv` for the exact per-pathway breakdown).

The 69 missing genes are retired/old HGNC symbols, not genes genuinely absent from our
data -- e.g. `YARS`/`GARS`/`CARS`/`AARS`/... (the aminoacyl-tRNA synthetase family,
renamed with a "1" suffix in 2018), `ATP5A1`/`ATP5B`/`ATP5J`/... (ATP synthase
subunits, renamed to the `ATP5F1x`/`ATP5Mx` scheme), and a large block of `HIST1H2A*`/
`HIST1H2B*`/`H2AF*` histone genes (renamed to the `H2AC*`/`H2BC*` scheme). These are
well-known, widely-documented HGNC renaming waves -- but **this was not individually
verified against HGNC/genenames.org for each of the 69 symbols** (that would need a
network call outside this task's authorized scope: GDC API + the named small public
files only), so treat the specific mapping as a strong hypothesis, not a confirmed
fact. **Decision made instead of guessing: the `combine` output drops these 69 columns
rather than keeping them as NaN.** NaN was checked empirically and does NOT crash this
repo's `MinMaxScaler`-based normalization (sklearn 1.5.2 fits with `nanmin`/`nanmax`),
but it also isn't caught or zeroed anywhere -- it would pass straight into whichever
pathway tensor includes that gene and silently corrupt that sample's loss during
training. Dropping the column is safer than a silent corruption and only costs 69 of
4999 columns (1.4%) on the secondary gene set; the primary Hallmark set is unaffected
(0 missing).

## Every exclusion, and why

From `manifests/patient_table_v1.csv`'s `exclusion_reason` (patients not in
`in_final_cohort`):

| Cohort | No primary-tumor slide | No primary-tumor RNA | No valid OS survival | Both slide+RNA missing | Both slide+survival missing |
|---|---|---|---|---|---|
| LUAD | 43 | 4 | 13 | 1 | 0 |
| KIRC | 23 | 3 | 2 | 1 | 0 |
| UCEC | 42 | 3 | 1 | 0 | 1 |

"No valid OS survival" means the TCGA-CDR row for that patient is missing OS/OS.time
entirely, or has OS.time <= 0 (per the task's instruction to exclude non-positive
survival time).

**A separate, smaller data-quality note** (not an exclusion -- these patients ARE in
the final cohort): 1 LUAD slide and 1 UCEC slide are barcode sample-type `02`
(Recurrent Tumor), and 1 KIRC slide is `05` (Additional - New Primary) -- all 3 were
excluded from `n_slides`/the per-slide metadata CSV (only `01` counts, matching blca's
own existing convention), but the patient still qualifies via their other `01` slide(s)
where they have one.

## Known gap carried forward, not fixed here

`survival_months_dss` has missing values for some final-cohort patients: **44 LUAD
rows (across the slide-level metadata CSV), 8 KIRC rows**; UCEC is fully complete (0
missing). **Confirmed by actually running it**: instantiating
`SurvivalDatasetFactory` with `label_col="survival_months_dss"` for LUAD crashes with
`ValueError: cannot convert float NaN to integer` inside
`_discretize_survival_months`. This repo's existing training scripts
(`run_omics_baseline.py`, `wsi_pipeline`) default to `--label_col
survival_months_dss` for the 5 original cohorts -- **whoever trains on LUAD/KIRC with
DSS needs to either drop the NaN rows first or switch to OS/PFI; this was not fixed
in this patient join**, since the task named OS as "the main endpoint" and doing so
would mean dropping patients from `in_final_cohort` for a different reason than stated.
Flagging this explicitly rather than silently picking a fix.

## Open questions

1. **Combine gene set's 69 missing genes**: are they genuinely absent, or renamed HGNC
   symbols? Strong circumstantial evidence for renames (see above), not independently
   verified against HGNC. A genenames.org lookup for the 69 symbols in
   `manifests/gene_coverage_summary.csv` would resolve this.
2. **DSS gap for LUAD/KIRC** (above) -- needs a decision before anyone trains on DSS
   for these two cohorts.
3. **KIRC site imbalance**: sites BP and B0 alone are 48% of the final cohort -- may
   constrain how evenly a site-held-out 5-fold split can be built.
4. **UCEC's single DSS-NaN patient and single survival-exclusion overlap** -- small
   numbers, not investigated further; see `patient_table_v1.csv` row-by-row if needed.
5. **`train` column** in the existing blca-style metadata schema: this repo's data
   dictionary already flags its purpose as unconfirmed for blca; the new cohorts' CSVs
   set it to `1.0` uniformly, per the task's explicit instruction, not because its
   meaning was resolved.

## Frozen patient table

`manifests/patient_table_v1.csv` -- md5 printed by
`scripts/data_prep/04_build_patient_table.py` on every run (recompute with `md5sum
manifests/patient_table_v1.csv` to check your own copy against a teammate's).

## Export folder

`$SCRATCH/idl_exports/v1/` (see its own `README.md` and `MD5SUMS`) -- 9 files, ~118 MB.
See `docs/drive_export.md` for how to get it to Goodness and Peter.

## Review checklist for Simbiat

1. **Duplicate-resolution calls** -- read every row of
   `manifests/rna_duplicate_resolution_log.csv` (20 patients total) and confirm the
   chosen file makes sense; the "plate ids not all numeric" fallback-to-mapped-reads
   path fired for most of them, which is a judgment call worth a second look:
   ```bash
   column -s, -t manifests/rna_duplicate_resolution_log.csv | less -S
   ```
2. **Spot-check the days/30 confirmation yourself** on a cohort other than BLCA, e.g.
   pull 5 LUAD patients' `OS.time` from `manifests/tcga_cdr_luad.csv` and divide by 30
   by hand against `datasets_csv/metadata/tcga_luad.csv`'s `survival_months`:
   ```bash
   python3 -c "
   import pandas as pd
   cdr = pd.read_csv('manifests/tcga_cdr_luad.csv').set_index('bcr_patient_barcode')
   meta = pd.read_csv('datasets_csv/metadata/tcga_luad.csv').drop_duplicates('case_id').set_index('case_id')
   for cid in meta.index[:5]:
       print(cid, cdr.loc[cid, 'OS.time']/30, meta.loc[cid, 'survival_months'])
   "
   ```
3. **Re-verify the combine gene set's 69 missing symbols** against genenames.org (or
   HGNC's bulk alias download) and report back whether they're confirmed renames --
   see `manifests/gene_coverage_summary.csv`.
4. **Confirm the LUAD/KIRC DSS gap** doesn't silently break anything already running:
   ```bash
   grep -rl "survival_months_dss" scripts/ wsi_pipeline/ scripts/narval/ 2>/dev/null
   ```
5. **Check the 4 non-`01` slides** (1 LUAD recurrent, 1 UCEC recurrent, 1 KIRC
   additional-new-primary) were correctly excluded from the per-slide metadata, not
   just noted:
   ```bash
   awk -F',' 'NR>1{print substr($3,14,2)}' datasets_csv/metadata/tcga_luad.csv | sort | uniq -c
   ```
   (should print only `01`)
6. **Re-run the smoke test** yourself after pulling this branch, to confirm it's not
   an artifact of this machine's state:
   ```bash
   source scripts/narval/env.sh
   python3 scripts/data_prep/08_smoke_test.py
   ```
7. **Check the export folder's MD5SUMS** actually match the files on disk right now
   (catches silent corruption or a stale copy):
   ```bash
   cd "$SCRATCH/idl_exports/v1" && md5sum -c MD5SUMS
   ```
8. **Confirm KIRC's oncotree_code choice** (`CCRCC`, not `KIRC`) is what the rest of
   the team expects downstream -- this follows the task's explicit instruction, but
   it's worth a second opinion:
   ```bash
   cut -d',' -f13 datasets_csv/metadata/tcga_kirc.csv | sort -u
   ```
