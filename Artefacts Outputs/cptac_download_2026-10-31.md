# CPTAC download — 2026-10-31

Full download of the CPTAC-LUAD/CCRCC/UCEC external-test slides and RNA, building on the
Phase 1 access check (`docs/cptac_access.md`, 2026-10-15).

## Step 0: space gate

`diskusage_report` before starting: scratch at **412K/1000K files** (below the 500K gate) —
proceeded. (This was already well under budget thanks to the same-day Tier 1 scratch cleanup,
`Artefacts Outputs/scratch_cleanup_plan_2026-10-31.md`.)

## Step 1: slide download list

Overlap patients = RNA (GDC, primary tumor) ∩ valid survival (`time >= 0` with event present,
i.e. `valid_os_days == True` in `cptac_clinical_<cohort>.csv`) ∩ at least one tumor slide
(`primaryAnatomicStructureModifier_CodeMeaning == "Neoplasm, Primary"` in idc-index's
`sm_index`, same field Phase 1 used — "Normal" and unlabeled slides excluded).

This is slightly stricter than the pre-existing `manifests/cptac/cptac_overlap.csv` (built by
`build_overlap.py`), which only required `os_days` to be present, not `>= 0` — so it still
counted the 7 patients (1 LUAD, 6 CCRCC) with the known small-negative-time GDC quirk
documented in `docs/cptac_access.md`. This task's own wording ("valid survival: time >= 0 with
event") excludes them, which is why the counts below are exactly 1 and 6 lower than
`cptac_overlap.csv`'s `overlap_all3` column for LUAD and CCRCC respectively.

| Cohort | Overlap patients | Slides (SM series, tumor only) | Total GB | Est. `.dcm` instances |
|---|---:|---:|---:|---:|
| LUAD | 205 | 597 | 246.65 | ~2,985 |
| CCRCC | 199 | 440 | 113.01 | ~2,200 |
| UCEC | 227 | 546 | 109.33 | ~2,730 |
| **Total** | **631** | **1,583** | **468.99** | **~7,915** |

The `.dcm`-instance estimate is **not** a precise count (idc-index's `sm_index` has no
instance-count field) — it's extrapolated from the 6 already-downloaded Phase 1 test slides
(4–6 `.dcm` files each, mean 5.0/series) times each cohort's series count. Still a useful sanity
check against the scratch file-count budget: ~7,915 files total is small next to the 500K gate.

Written: `manifests/cptac/cptac_slides_download_{luad,ccrcc,ucec}.csv` (PatientID,
StudyInstanceUID, SeriesInstanceUID, series_size_MB, SeriesDescription).

**Note on patient IDs:** two LUAD overlap patients use the older CPTAC discovery-cohort ID
format (`11LU016`, `11LU022`) instead of the `C3L-`/`C3N-` format the other patients use. This
is a known real CPTAC naming quirk (a handful of early LUAD cases predate the harmonized ID
scheme), not a bug — their RNA, survival and slide records all matched consistently across GDC
and IDC under that same ID string, confirming `build_overlap.py`'s premise that bare case IDs
are comparable across sources.

## Step 2–3: `download_slides.py` and smoke test

Wrote `scripts/cptac/download_slides.py` (`--cohort`, `--manifest`, `--out`, `--dry_run`,
`--limit`). Downloads into `<out>/<PatientID>/<SeriesInstanceUID>/` via
`idc_index.IDCClient.download_dicom_series`; skips a series whose folder's total size is
already within 2% of its manifest `series_size_MB` (DICOM series have no per-file manifest md5
to check against, unlike RNA, so size is the completeness proxy); appends one line per series
(never per `.dcm` instance) to `$SCRATCH/cptac/logs/<cohort>_slides.tsv`.

**Documentation fix needed:** `scripts/cptac/idc_slides_query.py`'s documented module-load line
(`module load StdEnv/2023 python/3.11 arrow/18.1.0`) is missing `scipy-stack` — without it,
`import idc_index` fails with `ModuleNotFoundError: No module named 'pandas'` inside the
`--no-download` idc venv, the same reason `scripts/narval/env.sh` needs it for the team venv.
Worked around for this task by adding `scipy-stack` to the module load; the docstring should be
corrected.

Smoke test (`--limit 2` per cohort): **6/6 series downloaded cleanly**, all 6 opened
successfully with `read_test_slide.py` (OpenSlide, DICOM driver):

| Cohort | Patient | Dimensions | Levels | MPP | Objective |
|---|---|---|---|---|---|
| LUAD | 11LU016 | 55775 x 48446 | 3 | 0.4942 | 20x |
| LUAD | 11LU022 | 59759 x 46441 | 3 | 0.4942 | 20x |
| CCRCC | C3L-00004 | 25895 x 23396 | 3 | 0.4942 | 20x |
| CCRCC | C3L-00010 | 27887 x 28108 | 3 | 0.4942 | 20x |
| UCEC | C3L-00006 | 27887 x 32487 | 3 | 0.4942 | 20x |
| UCEC | C3L-00008 | 23903 x 46744 | 3 | 0.4942 | 20x |

No failures — consistent with the Phase 1 check's finding that OpenSlide's DICOM driver reads
these directly, same reader as TCGA.

## Step 4: full slide download (running, not waited on)

tmux session `cptac-dl`, window 0, one cohort after another (**luad, then ucec, then ccrcc**,
as specified):

```bash
tmux new-session -d -s cptac-dl bash -c '
cd ~/idlf26_project/multimodal-survival_baseline
module load StdEnv/2023 python/3.11 arrow/18.1.0 scipy-stack
source "$SCRATCH/venvs/idc/bin/activate"
mkdir -p "$SCRATCH/cptac/logs"
for c in luad ucec ccrcc; do
  python3 scripts/cptac/download_slides.py --cohort "$c" > "$SCRATCH/cptac/logs/${c}_slides.out" 2>&1
done
'
```

**Observed rate (~10 minutes in):** LUAD at 5.2 GB downloaded, 25 series logged — roughly
**0.5 GB/min (~8.7 MB/s sustained)**. Per-file speed fluctuates 1–20 MB/s depending on
ramp-up/plateau behaviour seen in the download progress bars (typical for throttled S3-via-HTTPS
transfers). At that rate, LUAD's 246.65 GB would take on the order of **8–9 hours**; full run
(all 3 cohorts, 469 GB) correspondingly longer. Not waited on, per instructions — still running
in the background as of this report.

As of writing this report (some time after the 10-minute check): LUAD at 14 GB / 45 series
logged, CCRCC and UCEC not yet reached (still only their smoke-test entries in the log).

**Monitoring commands:**
```bash
tmux attach -t cptac-dl
tail -f $SCRATCH/cptac/logs/luad_slides.out
wc -l $SCRATCH/cptac/logs/*_slides.tsv
du -sh $SCRATCH/cptac/*/slides
diskusage_report
```

## Step 5: RNA download

Wrote `scripts/cptac/download_rna.py` (`--cohort {luad,ccrcc,ucec,all}`). Plain `urllib`
against `https://api.gdc.cancer.gov/data/<id>`, md5-verified, skips files already present with
the right md5 (so a second run resumes safely). Run in a second tmux window on the login node.

First pass: **978/990 downloaded, 12 failed** — all 12 failures were
`RemoteDisconnected: Remote end closed connection without response` (a transient GDC API
hiccup, not a code or data problem). Re-ran the same command once more (resumable by design):
**all 12 retried successfully, 0 failed** on the second pass.

| Cohort | Files | Result |
|---|---:|---|
| LUAD | 228 | 228/228 (8 needed a retry) |
| CCRCC | 315 | 315/315 (2 needed a retry) |
| UCEC | 447 | 447/447 (2 needed a retry) |
| **Total** | **990** | **990/990**, 0 failed after retry |

## Step 6: GENCODE check

Printed the `# gene-model:` header line from 3 CPTAC RNA files per cohort (9 total) and 2 TCGA
LUAD STAR-Counts files under `$RNA_ROOT`:

All 11 files read **`# gene-model: GENCODE v36`**.

**They match.** This resolves the open question flagged in `docs/cptac_access.md` ("the exact
`analysis.workflow_version` hash differs... confirming it requires reading the `# gene-model:`
comment line... this check didn't do"). Despite the different `analysis.workflow_version`
hashes GDC reports for CPTAC vs. TCGA files, the actual gene annotation is the same GENCODE v36
build — **no pathway-token gene-set remapping is needed** before training on CPTAC RNA.

## Disk and file-count usage after RNA

```
                            Description                Space         # of files
                  /home (user sadeniji)          44GB/  50GB         331K/ 500K
               /scratch (user sadeniji)          12TB/  20TB         415K/1000K
     /project (project def-uanazodo-ab)         727GB/1000GB         470K/ 500K
```

Scratch moved from 412K to 415K files (+3K, from 990 RNA files plus ~45 slide series so far —
well inside the 500K gate and the 1000K hard limit). Sizes so far:
`$SCRATCH/cptac/{luad,ccrcc,ucec}/rna` = 284 MB / 391 MB / 558 MB (990 files total, ~4 GB
matching the Phase 1 estimate); `$SCRATCH/cptac/{luad,ccrcc,ucec}/slides` = 14 GB / 380 MB /
392 MB so far (slide download still running, LUAD-only progress as of this report).

## Open questions

1. **Slide download will take hours, not minutes.** At the observed ~0.5 GB/min rate, the full
   469 GB across 3 cohorts could take roughly 15+ hours if it stays sequential at this rate.
   Scratch has ample file-count headroom (~585K files free under the 1M cap even after all
   ~7,915 slide `.dcm` files land), so this is a time cost, not a space/file-count risk — but
   worth checking back on `tmux attach -t cptac-dl` rather than assuming it finished overnight.
2. **`idc_slides_query.py`'s documented module-load command is missing `scipy-stack`** (see
   Step 2–3) — should be fixed in that script's docstring in a follow-up, since the next person
   to run it will hit the same `pandas` import error.
3. **The `.dcm`-instances-per-series estimate (~5/series) is extrapolated from only 6 sampled
   slides**, not a real per-series count (no such field exists in idc-index's metadata) — treat
   the ~7,915 total as a rough order-of-magnitude, not an exact figure.
4. **This task's overlap definition (205/199/227) differs slightly from the pre-existing
   `cptac_overlap.csv` (206/205/227)** because this task's wording ("time >= 0") excludes the 7
   patients with GDC's known small-negative-survival-time quirk, while `build_overlap.py`
   didn't filter on sign. Not a bug in either script — just two slightly different definitions
   of "valid survival" now coexisting in the repo (`cptac_overlap.csv` vs. this task's
   `cptac_slides_download_<cohort>.csv`). Worth the team picking one convention before training.
