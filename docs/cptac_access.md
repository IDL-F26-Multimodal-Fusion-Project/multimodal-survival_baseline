# CPTAC access check (external test set)

*Checked 2026-10-15. Read-only metadata check plus 6 test slides -- no full cohorts downloaded.*

Our survival models are trained on TCGA LUAD/KIRC/UCEC and need an external test set. CPTAC-3
is a pan-cancer cohort that includes matching tumor types -- CPTAC-LUAD, CPTAC-CCRCC (kidney,
matches TCGA KIRC), CPTAC-UCEC -- with the same kind of data (H&E slides, RNA-seq, clinical)
and the same patient IDs (e.g. `C3L-01032`, `C3N-01892`) across GDC, PDC and TCIA/IDC. This
check confirms the download routes actually work and counts how many patients have all three
data types plus usable survival, before committing to a full download.

## Routes

| Data type | Source | Tool | Works from Narval login node? | Size (our 3 cohorts) |
|---|---|---|---|---|
| RNA-seq (STAR-Counts) | GDC | `urllib.request` + GDC REST API (JSON) | Yes -- confirmed, metadata-only | 0.97 / 1.33 / 1.89 GB (luad/ccrcc/ucec), see table below |
| Clinical/survival | GDC | same, GDC `cases` endpoint | Yes -- confirmed | negligible (CSV output only) |
| Slides (DICOM) | IDC | `idc-index` (Python), throwaway venv | Yes -- confirmed, pure HTTPS via `s5cmd` | 482 / 215 / 177 GB total if fully downloaded; 6 test slides = ~120 MB |
| Slides (SVS) | TCIA | IBM Aspera Connect / Faspex | **Not checked by running it** -- see below | 431.5 / ~190-215 / ~154-177 GB (close to IDC's, different format) |

We used the GDC + IDC routes (both plain HTTPS, both confirmed working end to end). TCIA's
own SVS route was only researched, not attempted (see "TCIA route, on paper" below).

## Cohort assignment (important: CPTAC-3 is pan-cancer)

CPTAC-3 also contains lung squamous cell carcinoma (a separate cohort, CPTAC-LSCC), several
non-clear-cell kidney tumor types, brain/skin/pancreas/stomach/leukemia cases, and more.
Assignment used `primary_site` **and** `primary_diagnosis` together (`scripts/cptac/cohort_rules.py`):

| Cohort | `primary_site` | `primary_diagnosis` | Excludes |
|---|---|---|---|
| LUAD | bronchus and lung | adenocarcinoma, nos | squamous cell carcinoma (CPTAC-LSCC, 109 cases) |
| CCRCC | kidney | renal cell carcinoma, nos | papillary RCC (9), chromophobe RCC (2), oncocytoma (15, benign), angiomyolipoma (2, benign) |
| UCEC | uterus, nos | endometrioid adenocarcinoma, nos (+1 case coded just "adenocarcinoma, nos") | -- |

**Cross-checked against IDC**, which has its own, independently-curated collection per cancer
type (`idc_index.IDCClient().get_collections()` lists `cptac_luad`, `cptac_lscc`, `cptac_ccrcc`,
`cptac_ucec` as separate collections) -- the two sources agree on which patients belong to
which cohort.

## RNA-seq (GDC)

Workflow type is `STAR - Counts` for all three cohorts, matching our TCGA files. **Open
question:** the exact `analysis.workflow_version` hash differs from the TCGA files we already
downloaded (CPTAC: 3 different hashes seen across files, incl. `122a0dd1...`; TCGA-LUAD:
`eecca6e2...`) -- GDC's API doesn't expose the GENCODE annotation version directly, and
confirming it requires reading the `# gene-model:` comment line inside an actual file, which
this check didn't do (downloading RNA file content wasn't in scope). **Before training on
CPTAC RNA, read that header line on a couple of files and confirm it says the same GENCODE
version as our TCGA files (`GENCODE v36`)** -- if it doesn't, pathway-token gene sets may need
re-mapping.

Primary-tumor samples only, one manifest per cohort at `manifests/cptac/cptac_rna_<cohort>.txt`
(gdc-client format) plus a patient-ID sidecar `cptac_rna_patients_<cohort>.txt`:

| Cohort | RNA patients | RNA files | Download size |
|---|---|---|---|
| LUAD | 228 | 228 | 0.97 GB |
| CCRCC | 223 | 315 (some patients have >1 file -- CPTAC's multi-region tumor sampling) | 1.33 GB |
| UCEC | 240 | 447 (same reason) | 1.89 GB |

## Clinical and survival (GDC)

GDC alone was sufficient -- no field was mostly missing (worst case ~10% for `vital_status`/
survival time, concentrated in patients with no demographic/diagnoses record at all, not
scattered gaps), so PDC wasn't queried. `manifests/cptac/cptac_clinical_<cohort>.csv`, one row
per patient: `vital_status`, `os_days` (raw, see note below), `event`, `censorship` (repo
convention: `censorship = 1 - event`), `age_years`, `sex`, `stage` (AJCC, or FIGO for UCEC --
GDC stages UCEC with `figo_stage`, not `ajcc_pathologic_stage`), `grade`.

| Cohort | Patients | Valid survival (time present, >= 0, + event) | Deaths | Censoring rate | Median follow-up |
|---|---|---|---|---|---|
| LUAD | 230 | 207 | 57 | 0.725 | 477 days |
| CCRCC | 223 | 200 | 32 | 0.84 | 1036.5 days |
| UCEC | 241 | 228 | 35 | 0.846 | 1217.0 days |

**Note:** 7 patients total (1 LUAD, 6 CCRCC) have a small negative survival time (-6 to -9
days) in GDC's own data -- a known clinical-harmonization quirk (a follow-up/death date a few
days before the diagnosis reference date), not corruption. Excluded from "valid survival"
above; kept in the raw CSV for transparency.

Grade and sex are close to fully populated for all three cohorts; stage has a handful of
"Not Reported" cases (CCRCC: 17, same patients missing everything else below).

## Slides (IDC)

`idc-index` (throwaway venv at `$SCRATCH/venvs/idc` -- see hard rules; **not** installed into
the team venv) finds slide-microscopy (`Modality == "SM"`) series per collection:

| Cohort | Patients (any slide) | Slides (SM series) | Total size | Tumor slides | Normal slides | Unlabeled |
|---|---|---|---|---|---|---|
| LUAD | 244 | 1137 | 481.9 GB | 681 | 379 | 77 |
| CCRCC | 222 | 782 | 215.4 GB | 524 | 258 | 0 |
| UCEC | 250 | 883 | 177.1 GB | 593 | 277 | 13 |

**Telling tumor from normal-adjacent:** idc-index's `sm_index` table has a DICOM-coded field,
`primaryAnatomicStructureModifier_CodeMeaning`, with values `"Neoplasm, Primary"` (tumor) and
`"Normal"` -- a standard DICOM attribute, not a filename guess. Cross-checked against
`SeriesDescription` (`"HE tumor"` / `"HE normal"`), which agrees on every single row. The
"unlabeled" slides (77 in LUAD, 13 in UCEC) have neither code populated; what they are isn't
confirmed -- flagged as an open question below, not excluded by guesswork.

Each cohort's collection also includes non-pathology series (CT, MR, PET, segmentations,
RT structure sets) under the same collection ID -- these were filtered out by `Modality == "SM"`
before counting; the raw collection-level patient/series counts from `idc_index` are larger and
would overcount if used directly.

**Downloaded 2 tumor slides per cohort (6 total, the smallest in each cohort by size, to stay
light)** into `$SLIDES_ROOT/cptac_test/<cohort>/`, via `idc_index.IDCClient.download_dicom_series`
-> `s5cmd` over plain HTTPS from AWS S3. All 6 downloaded cleanly (~120 MB total).

## Which slide reader works

**OpenSlide (the team's existing `openslide/4.0.0` module) reads these DICOM slides directly
-- no extra tool needed.** One wrinkle: OpenSlide wants a path to **one specific `.dcm`
instance file** from the series (the largest one -- the base, highest-resolution instance),
not the series directory itself; it then auto-discovers the sibling pyramid-level instances by
`SeriesInstanceUID`. `scripts/cptac/read_test_slide.py` handles this automatically.

All 6 test slides opened and read successfully:

| Slide | Dimensions | Pyramid levels | MPP (base) | Objective power |
|---|---|---|---|---|
| luad / C3L-01924 | 12597 x 20077 | 3 | 0.323 um/px | 20x |
| luad / C3L-03262 | 9959 x 9023 | 2 | 0.494 um/px | 20x |
| ccrcc / C3L-00183 | 9959 x 11582 | 2 | 0.494 um/px | 20x |
| ccrcc / C3N-02005 | 11951 x 13888 | 3 | 0.494 um/px | 20x |
| ucec / C3L-01284 | 9959 x 11998 | 2 | 0.494 um/px | 20x |
| ucec / C3N-02274 | 9959 x 9603 | 2 | 0.494 um/px | 20x |

Every slide's base level is already close to 20x/0.5 um/px (CPTAC pathology scans are
typically captured at 20x base, unlike TCGA's mix of 20x/40x), so a 256x256 region was read
straight from level 0 in every case -- no downsampling needed, unlike `wsi_pipeline`'s TCGA
path which sometimes reads 40x slides at 512px and downsamples. `wsidicom` was never actually
needed; it remains the documented fallback in `read_test_slide.py` in case a future slide (a
different scanner/vendor) isn't one OpenSlide's DICOM driver supports.

**Phase 5 should read CPTAC slides with OpenSlide**, same as TCGA, with the one-`.dcm`-file
wrinkle above built into the loader.

## TCIA route, on paper (not attempted)

Researched only, per the hard rules -- no download attempted from TCIA.

- **Tool needed:** TCIA's CPTAC pathology SVS collections (confirmed on the live TCIA
  collection pages: CPTAC-LUAD 243 patients/1,137 images/431.5 GB; CPTAC-CCRCC 222
  patients/190 GB; CPTAC-UCEC 250 patients/154 GB -- all CC BY 4.0, no extra access
  agreement) are downloaded via **IBM Aspera Connect**, linked from a Faspex package -- **not**
  the NBIA Data Retriever (that's used for the DICOM radiology data only, on the same pages).
- **Works from a Narval login node?** Not verified. IBM Aspera Connect itself is a
  browser-plugin/GUI client. Aspera also ships a command-line client (`ascp`) that is commonly
  used headlessly on HPC systems elsewhere (no GUI, no root needed) -- but this depends on
  outbound UDP for its FASP transfer protocol, which some HPC login-node firewalls block or
  throttle, and that hasn't been tested on Narval specifically. Treat as "maybe, unconfirmed,"
  not "yes."
- **Bottom line:** the IDC/DICOM route we used (plain HTTPS via `idc-index`) is clearly the
  more login-node-friendly option of the two, and it's the one that's actually confirmed
  working here. TCIA/Aspera would only be worth pursuing if a future need (e.g. the original
  vendor-native SVS pixel data, rather than DICOM-wrapped) specifically requires it.

## Patient overlap (slides + RNA + survival)

`manifests/cptac/cptac_overlap.csv`:

| cohort | rna_patients | slide_patients | n_slides | slides_total_GB | survival_patients | overlap_all3 | deaths_all3 | censoring_rate | median_followup_days | rna_download_GB |
|---|---|---|---|---|---|---|---|---|---|---|
| luad | 228 | 244 | 1137 | 481.9 | 208 | 206 | 55 | 0.733 | 489.5 | 0.965 |
| ccrcc | 223 | 222 | 782 | 215.4 | 206 | 205 | 33 | 0.839 | 912.0 | 1.334 |
| ucec | 240 | 250 | 883 | 177.1 | 228 | 227 | 34 | 0.850 | 1239.0 | 1.893 |

Overlap is very high relative to each cohort's RNA/survival patient counts (206/208, 205/206,
227/228) -- CPTAC's multi-modal collection design means nearly every patient with usable
survival also has both slides and RNA.

## Open questions

- **GENCODE version match (RNA):** not confirmed -- see "RNA-seq (GDC)" above. Needs reading
  one file's header before pathway-token gene sets are trusted on CPTAC.
- **77 LUAD + 13 UCEC "unlabeled" slides:** neither tumor nor normal per
  `primaryAnatomicStructureModifier_CodeMeaning`. Not investigated further (out of scope for
  this check) -- don't assume they're tumor.
- **TCIA/Aspera on a Narval login node:** genuinely unknown; would need an actual connectivity
  test (not attempted, per the hard rules) before relying on it.
- **CCRCC "renal cell carcinoma, nos" == clear cell RCC?** Assumed yes (matches CPTAC's own
  "CCRCC" cohort naming and IDC's separate `cptac_ccrcc` collection), but GDC's diagnosis code
  itself doesn't say "clear cell" explicitly -- worth a sanity check against CPTAC's own
  published cohort description if this becomes load-bearing.

## Verdict

- **LUAD: usable as external test.** 206 patients with slide + primary-tumor RNA + valid
  survival, 55 deaths -- the best-powered of the three.
- **CCRCC: usable but few deaths (wide confidence interval expected).** 205 patients overlap,
  but only 33 deaths.
- **UCEC: usable but few deaths (wide confidence interval expected).** 227 patients overlap,
  but only 34 deaths -- consistent with UCEC's generally better prognosis.

All three clear the bar for "the route works and the data is there"; LUAD is the one with
enough events for a tight confidence interval on its own, CCRCC and UCEC will need either a
pooled analysis or wider error bars reported honestly.
