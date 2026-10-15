"""CPTAC clinical/survival (GDC) query -- Phase 1 CPTAC access check.

Pulls demographic, diagnoses and follow_ups for every CPTAC-3 case in our 3 cohorts
(same assignment as gdc_rna_query.py), computes overall-survival time and event per
patient, and reports per-cohort survival completeness. Metadata only, no downloads.

OS time / event, matching this repo's `censorship = 1 - event` convention
(docs/data_dictionary.md): event = 1 if demographic.vital_status == "Dead" (censorship
0), else 0 (censorship 1). Time (days): days_to_death if dead; otherwise the largest of
diagnoses.days_to_last_follow_up and follow_ups.days_to_follow_up (CPTAC often has
several follow_ups entries per case -- the latest one is the right censoring time).

Usage (from repo root):
    python scripts/cptac/gdc_clinical_query.py
Writes manifests/cptac/cptac_clinical_<cohort>.csv and prints a per-cohort summary
(patients with valid survival, deaths, censoring rate, median follow-up, and which
fields are mostly missing).
"""
import csv
import json
import os
import sys
import urllib.request
from collections import defaultdict
from statistics import median

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cohort_rules import assign_cohort  # noqa: E402

API = "https://api.gdc.cancer.gov"
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT_DIR = os.path.join(REPO_ROOT, "manifests", "cptac")

# UCEC is staged with FIGO, not AJCC, in GDC's model -- fall back to whichever is present.
STAGE_FIELDS = ("ajcc_pathologic_stage", "figo_stage")


def gdc_post(endpoint, payload):
    req = urllib.request.Request(
        f"{API}/{endpoint}",
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def fetch_all_cases():
    filters = {"op": "in", "content": {"field": "project.project_id", "value": ["CPTAC-3"]}}
    fields = ",".join([
        "submitter_id", "primary_site",
        "demographic.vital_status", "demographic.days_to_death",
        "demographic.age_at_index", "demographic.sex_at_birth",
        "diagnoses.primary_diagnosis", "diagnoses.days_to_last_follow_up",
        "diagnoses.age_at_diagnosis", "diagnoses.ajcc_pathologic_stage",
        "diagnoses.figo_stage", "diagnoses.tumor_grade",
        "follow_ups.days_to_follow_up",
    ])
    hits, frm, size = [], 0, 1000
    while True:
        res = gdc_post("cases", {"filters": filters, "fields": fields, "size": size, "from": frm})
        page = res["data"]["hits"]
        hits += page
        total = res["data"]["pagination"]["total"]
        frm += size
        if frm >= total:
            break
    return hits


def days_to_years(days):
    return round(days / 365.25, 1) if days is not None else None


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    cases = fetch_all_cases()
    print(f"CPTAC-3 total cases (all cancer types): {len(cases)}")

    by_cohort = defaultdict(list)
    for c in cases:
        diagnoses = c.get("diagnoses", [{}])
        primary_diagnosis = diagnoses[0].get("primary_diagnosis") if diagnoses else None
        cohort = assign_cohort(c.get("primary_site"), primary_diagnosis)
        if cohort is None:
            continue
        by_cohort[cohort].append(c)

    for cohort, cases_c in sorted(by_cohort.items()):
        rows = []
        missing = defaultdict(int)
        for c in cases_c:
            demo = c.get("demographic", {}) or {}
            diag = (c.get("diagnoses") or [{}])[0]
            follow_ups = c.get("follow_ups") or []

            vital_status = demo.get("vital_status")
            days_to_death = demo.get("days_to_death")
            follow_up_days = [d.get("days_to_follow_up") for d in follow_ups if d.get("days_to_follow_up") is not None]
            if diag.get("days_to_last_follow_up") is not None:
                follow_up_days.append(diag["days_to_last_follow_up"])
            last_follow_up = max(follow_up_days) if follow_up_days else None

            if vital_status == "Dead":
                event, os_days = 1, days_to_death
            elif vital_status == "Alive":
                event, os_days = 0, last_follow_up
            else:
                event, os_days = None, None  # vital_status missing/"Not Reported"

            # a handful of cases (~1% across all 3 cohorts) have a small negative
            # days_to_death/days_to_last_follow_up (-6 to -9 days) -- a known GDC
            # clinical-harmonization quirk (a follow-up/death date recorded a few days
            # before the diagnosis reference date), not a sign of broader corruption.
            # Keep the raw value in the CSV for transparency (os_days), but track
            # separately whether it's usable as a survival time (valid_os_days).
            valid_os_days = os_days is not None and os_days >= 0

            stage = next((diag.get(f) for f in STAGE_FIELDS if diag.get(f)), None)
            age_years = days_to_years(diag.get("age_at_diagnosis")) or demo.get("age_at_index")

            row = {
                "case_id": c["submitter_id"],
                "vital_status": vital_status,
                "os_days": os_days,
                "valid_os_days": valid_os_days,
                "event": event,
                "censorship": None if event is None else (1 - event),
                "age_years": age_years,
                "sex": demo.get("sex_at_birth"),
                "stage": stage,
                "grade": diag.get("tumor_grade"),
            }
            rows.append(row)
            placeholder = {None, "not reported", "unknown", "gx", "not allowed to collect", "nx"}
            for field in ("vital_status", "os_days", "age_years", "sex", "stage", "grade"):
                val = row[field]
                if val is None or (isinstance(val, str) and val.strip().lower() in placeholder):
                    missing[field] += 1

        out_path = os.path.join(OUT_DIR, f"cptac_clinical_{cohort}.csv")
        with open(out_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

        n = len(rows)
        valid = [r for r in rows if r["valid_os_days"] and r["event"] is not None]
        n_negative = sum(1 for r in rows if r["os_days"] is not None and not r["valid_os_days"])
        deaths = sum(1 for r in valid if r["event"] == 1)
        censoring_rate = round(1 - deaths / len(valid), 3) if valid else None
        med_followup = round(median(r["os_days"] for r in valid), 1) if valid else None

        print(f"\n=== {cohort} ({n} patients total) ===")
        print(f"  valid survival (time + event present, time >= 0): {len(valid)}"
              + (f"  ({n_negative} excluded for a negative time -- see script docstring)" if n_negative else ""))
        print(f"  deaths: {deaths}  censoring_rate: {censoring_rate}  median_followup_days: {med_followup}")
        print(f"  missing per field (of {n}): " + ", ".join(f"{k}={v}" for k, v in missing.items()))
        print(f"  -> {out_path}")


if __name__ == "__main__":
    main()
