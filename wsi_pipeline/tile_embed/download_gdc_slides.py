"""Download a few open-access TCGA diagnostic slides from the GDC (no login needed)."""
import argparse                                   # reads options typed on the command line
from pathlib import Path                          # easy file paths

import requests                                   # talks to websites

API = "https://api.gdc.cancer.gov"                # the GDC web address


def field(name, value):
    """One filter: this field must equal this value."""
    return {"op": "in", "content": {"field": name, "value": [value]}}


def main():
    ap = argparse.ArgumentParser()                                          # command-line options
    ap.add_argument("--project", default="TCGA-LUAD")                       # which cancer cohort
    ap.add_argument("--n", type=int, default=8)                             # how many slides
    ap.add_argument("--max-mb", type=int, default=700)                      # skip very big files
    ap.add_argument("--out", default="data/slides")                         # where to save
    a = ap.parse_args()                                                     # read them
    out = Path(a.out)                                                       # output folder
    out.mkdir(parents=True, exist_ok=True)                                  # create it
    body = {                                                                # what we ask the GDC for
        "filters": {"op": "and", "content": [
            field("cases.project.project_id", a.project),                   # this cohort
            field("data_type", "Slide Image"),                              # slide images only
            field("experimental_strategy", "Diagnostic Slide"),             # diagnostic (DX) slides, not frozen tissue
            field("access", "open"),                                        # no login needed
        ]},
        "fields": "file_id,file_name,file_size,cases.submitter_id",         # what to get back about each file
        "sort": "file_size:asc",                                            # smallest first
        "size": 500,                                                        # look at up to 500 files
    }
    hits = requests.post(f"{API}/files", json=body, timeout=60).json()["data"]["hits"]  # ask the GDC
    picked, sites = [], set()                                               # chosen slides, hospitals already used
    for h in hits:                                                          # go through results, smallest first
        site = h["file_name"][5:7]                                          # hospital code: TCGA-XX-... characters 6-7
        if h["file_size"] > a.max_mb * 1e6 or site in sites:                # too big, or this hospital is already covered
            continue                                                        # skip it
        picked.append(h)                                                    # take it
        sites.add(site)                                                     # remember the hospital
        if len(picked) == a.n:                                              # enough slides
            break
    for h in picked:                                                        # download each one
        dest = out / h["file_name"]                                         # where it will be saved
        if dest.exists():                                                   # already downloaded earlier
            print("have", dest.name)
            continue
        print("downloading", dest.name, round(h["file_size"] / 1e6), "MB")  # progress
        with requests.get(f"{API}/data/{h['file_id']}", stream=True, timeout=120) as r:  # start the download
            r.raise_for_status()                                            # stop if the GDC returned an error
            with open(str(dest) + ".part", "wb") as f:                      # write to a temporary name
                for chunk in r.iter_content(1 << 20):                       # 1 MB at a time
                    f.write(chunk)
        Path(str(dest) + ".part").rename(dest)                              # rename when complete
    print("done:", len(picked), "slides in", out)


if __name__ == "__main__":
    main()