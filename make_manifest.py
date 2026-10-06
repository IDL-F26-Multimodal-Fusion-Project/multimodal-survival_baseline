"""Build a GDC download manifest for the exact diagnostic slides SurvPath uses.
Usage:  python make_manifest.py hnsc   (or blca, brca, coadread, stad)
Run from the repo root."""
import sys, requests, pandas as pd

cohort = sys.argv[1].lower()
meta = pd.read_csv(f"datasets_csv/metadata/tcga_{cohort}.csv")
wanted = sorted(set(meta["slide_id"]))
print(f"{cohort}: {meta.case_id.nunique()} patients, {len(wanted)} slides listed in SurvPath CSV")

rows = []
for i in range(0, len(wanted), 200):
    filters = {"op": "in", "content": {"field": "file_name", "value": wanted[i:i+200]}}
    r = requests.post("https://api.gdc.cancer.gov/files", json={
        "filters": filters, "fields": "file_id,file_name,md5sum,file_size,state",
        "format": "JSON", "size": 1000}, timeout=120)
    r.raise_for_status()
    rows += r.json()["data"]["hits"]

found = {h["file_name"] for h in rows}
missing = [w for w in wanted if w not in found]
man = pd.DataFrame([{"id": h["file_id"], "filename": h["file_name"], "md5": h["md5sum"],
                     "size": h["file_size"], "state": h.get("state", "released")} for h in rows])
out = f"gdc_manifest_{cohort}.txt"
man.to_csv(out, sep="\t", index=False)
print(f"found {len(man)} on GDC, missing {len(missing)}; total {man['size'].sum()/1e9:.0f} GB -> {out}")
if missing:
    open(f"missing_{cohort}.txt", "w").write("\n".join(missing))
