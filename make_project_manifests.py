"""Manifests for a whole TCGA project. Usage: python make_project_manifests.py LUAD
Writes manifests/gdc_manifest_<c>_slides.txt (diagnostic .svs) and _rna.txt (STAR-Counts)."""
import os, sys, requests, pandas as pd
c = sys.argv[1].upper(); proj = f"TCGA-{c}"; API = "https://api.gdc.cancer.gov"
os.makedirs("manifests", exist_ok=True)
def eq(field, val): return {"op": "in", "content": {"field": field, "value": [val]}}
def manifest(name, extra):
    f = {"op": "and", "content": [eq("cases.project.project_id", proj), eq("access", "open")] + extra}
    r = requests.post(f"{API}/files", json={"filters": f, "fields": "file_id,file_name,md5sum,file_size,state",
                                            "format": "JSON", "size": 10000}, timeout=300)
    r.raise_for_status(); hits = r.json()["data"]["hits"]
    df = pd.DataFrame([{"id": h["file_id"], "filename": h["file_name"], "md5": h["md5sum"],
                        "size": h["file_size"], "state": h.get("state", "released")} for h in hits])
    out = f"manifests/gdc_manifest_{c.lower()}_{name}.txt"; df.to_csv(out, sep="\t", index=False)
    print(f"{proj} {name}: {len(df)} files, {df['size'].sum()/1e9:.1f} GB -> {out}")
manifest("slides", [eq("data_type", "Slide Image"), eq("experimental_strategy", "Diagnostic Slide")])
manifest("rna", [eq("data_type", "Gene Expression Quantification"), eq("analysis.workflow_type", "STAR - Counts")])
