"""Phase 1 patient join, step A4: fetch TCGA-CDR (Liu et al., Cell 2018) survival/clinical.

Run inside the throwaway tools venv (NOT the team venv -- this needs openpyxl):
    module load StdEnv/2023 python/3.11
    virtualenv --no-download $SCRATCH/venvs/tools && source $SCRATCH/venvs/tools/bin/activate
    pip install openpyxl
    python scripts/data_prep/03_fetch_tcga_cdr.py

File identity, verified by hand before this script existed (not hardcoded blind):
GDC's publication page for the paper (https://gdc.cancer.gov/about-data/publications/
PanCan-Clinical-2018) lists one supplemental file, TCGA-CDR-SupplementalTableS1.xlsx,
served from the GDC data API at a fixed UUID. md5 is checked against the server's own
Content-MD5 header on every download (cached after the first one, at
$SCRATCH/tcga_cdr_cache/).

Confirmed against this repo's own BLCA data (359 matched patients, see docs/patient_join.md):
OS.time/DSS.time/PFI.time are in DAYS (survival_months = time/30, exact to float
precision); OS/DSS/PFI are 1=event, repo censorship = 1-event; age_at_initial_pathologic_
diagnosis is already in years; gender "FEMALE"/"MALE" -> is_female. All exact matches,
not approximations.

Writes manifests/tcga_cdr_<cohort>.csv for luad/kirc/ucec (filtered from the pan-cancer
sheet; the full ~11,160-patient sheet isn't committed, only our 3 cohorts' ~1,600 rows).
"""
import csv
import hashlib
import os
import sys
import urllib.request

import openpyxl

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MANIFEST_DIR = os.path.join(REPO_ROOT, "manifests")
CACHE_DIR = os.path.join(os.environ.get("SCRATCH", "/tmp"), "tcga_cdr_cache")
FILE_UUID = "1b5f413e-a8d1-4d10-92eb-7c4ae739ed81"
FILE_NAME = "TCGA-CDR-SupplementalTableS1.xlsx"
URL = f"https://api.gdc.cancer.gov/data/{FILE_UUID}"
COHORTS = {"luad": "LUAD", "kirc": "KIRC", "ucec": "UCEC"}


def fetch_xlsx():
    os.makedirs(CACHE_DIR, exist_ok=True)
    path = os.path.join(CACHE_DIR, FILE_NAME)
    if os.path.exists(path):
        print(f"using cached {path}")
        return path
    print(f"downloading {URL} -> {path}")
    req = urllib.request.Request(URL)
    with urllib.request.urlopen(req, timeout=120) as r:
        server_md5 = r.headers.get("Content-MD5")
        data = r.read()
    local_md5 = hashlib.md5(data).hexdigest()
    if server_md5 and server_md5 != local_md5:
        raise RuntimeError(f"md5 mismatch: server said {server_md5}, got {local_md5}")
    with open(path, "wb") as fh:
        fh.write(data)
    print(f"md5 {local_md5} OK ({len(data)} bytes)")
    return path


def main():
    xlsx_path = fetch_xlsx()
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    ws = wb["TCGA-CDR"]
    rows = ws.iter_rows(values_only=True)
    header = list(next(rows))
    header[0] = "row_num"
    type_idx = header.index("type")

    os.makedirs(MANIFEST_DIR, exist_ok=True)
    buckets = {code: [] for code in COHORTS.values()}
    for r in rows:
        t = r[type_idx]
        if t in buckets:
            buckets[t].append(r)

    for cohort, code in COHORTS.items():
        out_path = os.path.join(MANIFEST_DIR, f"tcga_cdr_{cohort}.csv")
        with open(out_path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(buckets[code])
        print(f"{cohort} ({code}): {len(buckets[code])} patients -> {out_path}")


if __name__ == "__main__":
    main()
