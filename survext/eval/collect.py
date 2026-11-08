"""Merge every run's metrics.json into one results CSV, plus a summary table.

    python -m survext.eval.collect --results_root $RESULTS_ROOT
    python -m survext.eval.collect --results_root $RESULTS_ROOT --compare R0 E1.1 --cohort luad
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.eval.stats import paired_compare, summarise  # noqa: E402

KEEP = ["config_id", "model", "cohort", "fold", "seed", "cindex", "cindex_ipcw", "ibs", "n", "n_events",
        "n_train", "n_test", "git_commit", "git_dirty", "minutes", "finished_utc"]


def collect(results_root: str) -> pd.DataFrame:
    rows = []
    for p in glob.glob(os.path.join(results_root, "survext", "*", "*", "seed*", "fold*", "metrics.json")):
        with open(p) as f:
            r = json.load(f)
        rows.append({k: r.get(k) for k in KEEP})
    return pd.DataFrame(rows, columns=KEEP).sort_values(["config_id", "cohort", "seed", "fold"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--out", default=None, help="default <results_root>/survext/all_runs.csv")
    ap.add_argument("--compare", nargs=2, metavar=("REF", "OTHER"))
    ap.add_argument("--cohort", default="luad")
    ap.add_argument("--configs", nargs="*", default=None, help="keep only these config_ids")
    a = ap.parse_args(argv)
    df = collect(a.results_root)
    if a.configs:
        df = df[df["config_id"].isin(a.configs)]
    out = a.out or os.path.join(a.results_root, "survext", "all_runs.csv")
    df.to_csv(out, index=False)
    s = summarise(df)
    s.to_csv(out.replace(".csv", "_summary.csv"), index=False)
    pd.set_option("display.width", 200)
    print(f"{len(df)} runs -> {out}")
    print(s.round(3).to_string(index=False))
    if a.compare:
        for m in ("cindex", "cindex_ipcw", "ibs"):
            print(paired_compare(df, a.compare[0], a.compare[1], a.cohort, m))


if __name__ == "__main__":
    main()
