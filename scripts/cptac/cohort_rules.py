"""Shared CPTAC-3 -> {luad, ccrcc, ucec} cohort assignment, used by every script in
scripts/cptac/ so the RNA, clinical and slide counts all apply the same definition.

CPTAC-3 is pan-cancer; derived from GDC case facets (see gdc_rna_query.py's docstring
for the full breakdown) on 2026-10-15:
  "bronchus and lung" splits into adenocarcinoma (LUAD, 230 cases) and squamous cell
  carcinoma (LSCC, 109 cases, a separate CPTAC cohort) -- diagnosis, not site, decides.
  "kidney" splits into renal cell carcinoma NOS (CCRCC, 223), papillary RCC (9),
  chromophobe RCC (2), oncocytoma (15, benign), angiomyolipoma (2, benign) and others.
  "uterus, nos" is almost entirely endometrioid adenocarcinoma (UCEC, 240), plus 1 case
  coded as the more generic "adenocarcinoma, nos" that we also accept as UCEC.
Cross-checked against IDC collection membership in idc_slides_query.py.
"""

COHORT_RULES = {
    "luad": {"site": "bronchus and lung", "diagnoses": {"adenocarcinoma, nos"}},
    "ccrcc": {"site": "kidney", "diagnoses": {"renal cell carcinoma, nos"}},
    "ucec": {"site": "uterus, nos", "diagnoses": {"endometrioid adenocarcinoma, nos", "adenocarcinoma, nos"}},
}

# IDC's collection names for the matching slide cohorts (idc_slides_query.py).
IDC_COLLECTION = {"luad": "cptac_luad", "ccrcc": "cptac_ccrcc", "ucec": "cptac_ucec"}


def assign_cohort(primary_site, primary_diagnosis):
    site = (primary_site or "").lower()
    diag = (primary_diagnosis or "").lower()
    for cohort, rule in COHORT_RULES.items():
        if site == rule["site"] and diag in rule["diagnoses"]:
            return cohort
    return None
