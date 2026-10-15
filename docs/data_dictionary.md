# Data dictionary: `datasets_csv/`

Every column in the clinical and metadata CSVs for the 5 cohorts that have them today
(blca, brca, coadread, hnsc, stad). The new LUAD/KIRC/UCEC files should match this
schema exactly, so `datasets/dataset_survival.py` loads them unchanged.

## `clinical_data/tcga_<cohort>_clinical.csv`

One row per patient.

| Column | Meaning | Values seen |
|---|---|---|
| `case_id` | TCGA case barcode, first 12 characters (one row per patient) | e.g. `TCGA-2F-A9KO` |
| `stage` | AJCC clinical stage | `0`, `I`, `II`, `III`, `IV`, `N/A` |
| `grade` | Tumor grade | `G1`-`G4`, `N/A` (not all grades present in every cohort) |
| `subtype` | Cohort/OncoTree code for this row | matches the cohort, e.g. `BLCA` |

## `metadata/tcga_<cohort>.csv`

One row per **slide** (a patient with 2 slides gets 2 rows; `case_id` repeats).

| Column | Meaning | Units / values |
|---|---|---|
| `case_id` | TCGA case barcode, first 12 characters | e.g. `TCGA-2F-A9KO` |
| `slide_id` | GDC slide filename (`.svs`), the join key to patch features | e.g. `TCGA-2F-A9KO-01Z-00-DX1...svs` |
| `age` | Age at diagnosis | years |
| `site` | Tissue source site -- barcode characters 6-7 | 2-character code, e.g. `2F` |
| `survival_months` | Time to last follow-up or death, overall survival (OS) endpoint | months |
| `survival_months_dss` | Same, disease-specific survival (DSS) endpoint | months |
| `survival_months_pfi` | Same, progression-free interval (PFI) endpoint | months |
| `censorship` | OS censorship: **`0` = death observed, `1` = censored** (`censorship = 1 - event`) | `0` / `1` |
| `censorship_dss` | Same convention, for the DSS endpoint | `0` / `1` |
| `censorship_pfi` | Same convention, for the PFI endpoint | `0` / `1` |
| `is_female` | Sex | `0` = male, `1` = female |
| `oncotree_code` | OncoTree disease code for this row | matches the cohort, e.g. `BLCA` |
| `train` | Present in every row (e.g. BLCA: 379 `1.0` / 44 `0.0` out of 423 rows). Purpose not confirmed -- **not** read by `datasets/dataset_survival.py`'s `return_splits`; fold membership comes entirely from `splits/5foldcv/`, not this column. Treat as informational only until someone traces its origin in the original SurvPath release. | `0.0` / `1.0` |

Which endpoint `main.py` actually trains on is chosen by `--label_col` (one of
`survival_months`, `survival_months_dss`, `survival_months_pfi`) together with the
matching `--censorship_var`-style column, set in `datasets/dataset_survival.py`. Every
script in this repo currently uses the DSS endpoint (`survival_months_dss` /
`censorship_dss`).
