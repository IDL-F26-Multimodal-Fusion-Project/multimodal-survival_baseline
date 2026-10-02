"""Build gdc-client manifests for every slide listed in datasets_csv/metadata/tcga_*.csv.
Run from wsi_pipeline/:  python make_manifests.py .. manifests   (needs internet)
GDC file names can differ in letter case from the repo's slide_id; extract_features.py maps them back."""
import json, sys, os, requests, pandas as pd
REPO = sys.argv[1] if len(sys.argv) > 1 else ".."
OUT = sys.argv[2] if len(sys.argv) > 2 else "manifests"
os.makedirs(OUT, exist_ok=True)
for s in ["blca", "brca", "coadread", "hnsc", "stad"]:
    names = sorted(pd.read_csv(f"{REPO}/datasets_csv/metadata/tcga_{s}.csv").slide_id.unique())
    hits = []
    for i in range(0, len(names), 200):
        filt = {"op": "in", "content": {"field": "file_name", "value": names[i:i+200]}}
        r = requests.post("https://api.gdc.cancer.gov/files", json={
            "filters": filt, "fields": "file_id,file_name,md5sum,file_size,state", "size": 1000})
        r.raise_for_status()
        hits += r.json()["data"]["hits"]
    df = pd.DataFrame(hits).drop(columns=["id"], errors="ignore").rename(columns={"file_id": "id", "file_name": "filename", "file_size": "size", "md5sum": "md5"})
    df = df.drop_duplicates("filename")
    missing = sorted(set(n.lower() for n in names) - set(f.lower() for f in df.filename))
    df[["id", "filename", "md5", "size", "state"]].to_csv(f"{OUT}/gdc_manifest_{s}.txt", sep="\t", index=False)
    if missing:
        open(f"{OUT}/missing_{s}.txt", "w").write("\n".join(missing))
    print(f"{s}: {len(names)} slides listed, {len(df)} found on GDC, {len(missing)} missing, {df['size'].sum()/1e12:.2f} TB")
