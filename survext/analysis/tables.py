"""Report tables from every run's metrics.json (one command, no numbers copied by hand).

    python -m survext.analysis.tables --out baseline_results/final

Writes CSV + Markdown:
  main_table      per config x cohort: runs, mean +- sd of c-index / IPCW c-index / IBS, a
                  fold-bootstrap 95% CI of the mean c-index (S7), and the paired comparison
                  with its reference config (REFS; default R0): mean difference, folds won,
                  Wilcoxon p over fold x seed pairs and over the 5 fold means.
  s3_variance     fold-to-fold vs seed-to-seed spread of the c-index.
  s4_missing      survpath_ext runs scored with the slide or the RNA removed.
  external        CPTAC external test (survext.eval.external): per-seed mean and the 3-seed
                  ensemble (mean of risk ranks) with a bootstrap 95% CI.
Note on p-values: the 15 fold x seed pairs share 5 test folds, so they are not independent
and their p-values run low; with 5 fold means the smallest possible two-sided p is 0.0625.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.eval.stats import bootstrap_cindex  # noqa: E402

# reference for each paired comparison (default R0)
REFS = {"R0": None, "B1": "R0", "B2": "R0", "B2h": "R0", "B3": "R0", "B4": "R0",
        "S1_R0": "R0", "S1_B4": "B4", "S1_B3": "B3", "S1_B1": "B1", "S1_B2": "B2", "S1_B2h": "B2h", "S1_F": "F", "B5": "B4", "D_ES": "D_IV", "D3a": "B3", "D3b": "B4",
        "E1.5": "E1.1", "E3.5c": "E3.5a", "E3.5d": "E3.5b"}
METRICS = ("cindex", "cindex_ipcw", "ibs")


def load_runs(results_root: str) -> pd.DataFrame:
    rows = []
    for p in glob.glob(os.path.join(results_root, "survext", "*", "*", "seed*", "fold*", "metrics.json")):
        with open(p) as f:
            r = json.load(f)
        rows.append({k: v for k, v in r.items() if not isinstance(v, (dict, list))})
    return pd.DataFrame(rows)


def fold_means(df, cfg, coh, metric="cindex"):
    d = df[(df.config_id == cfg) & (df.cohort == coh)]
    return d.groupby("fold")[metric].mean()


def fold_bootstrap_ci(fm: pd.Series, n=2000, seed=0):
    if len(fm) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    v = fm.values
    boots = v[rng.integers(0, len(v), (n, len(v)))].mean(axis=1)
    return float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def compare(df, ref, cfg, coh):
    a = df[(df.config_id == ref) & (df.cohort == coh)].set_index(["fold", "seed"])["cindex"]
    b = df[(df.config_id == cfg) & (df.cohort == coh)].set_index(["fold", "seed"])["cindex"]
    out = {"ref": ref}
    common = a.index.intersection(b.index)
    d = (b.loc[common] - a.loc[common]).dropna()
    fa, fb = fold_means(df, ref, coh), fold_means(df, cfg, coh)
    fc = fa.index.intersection(fb.index)
    fd = (fb.loc[fc] - fa.loc[fc])
    out["delta"] = float(fd.mean()) if len(fd) else np.nan  # on fold means: also works for 1-seed Cox
    out["folds_won"] = f"{int((fd > 0).sum())}/{len(fd)}"
    out["p_pairs"] = float(wilcoxon(d).pvalue) if len(d) >= 5 and np.any(d != 0) else np.nan
    out["p_folds"] = float(wilcoxon(fd).pvalue) if len(fd) >= 5 and np.any(fd != 0) else np.nan
    return out


def main_table(df):
    rows = []
    for (cfg, coh), d in df.groupby(["config_id", "cohort"]):
        r = {"config_id": cfg, "cohort": coh, "runs": len(d), "seeds": d.seed.nunique(), "folds": d.fold.nunique()}
        for m in METRICS:
            r[f"{m}_mean"] = d[m].mean()
            r[f"{m}_sd"] = d[m].std(ddof=1) if len(d) > 1 else np.nan
        r["ci_low"], r["ci_high"] = fold_bootstrap_ci(fold_means(df, cfg, coh))
        ref = REFS.get(cfg, "R0")
        if ref and ((df.config_id == ref) & (df.cohort == coh)).any():
            r.update(compare(df, ref, cfg, coh))
        rows.append(r)
    return pd.DataFrame(rows)


def s3_variance(df):
    rows = []
    for (cfg, coh), d in df.groupby(["config_id", "cohort"]):
        if d.seed.nunique() < 2 or d.fold.nunique() < 2:
            continue
        rows.append({"config_id": cfg, "cohort": coh,
                     "sd_between_folds": d.groupby("fold").cindex.mean().std(ddof=1),
                     "sd_between_seeds_within_fold": np.sqrt(d.groupby("fold").cindex.var(ddof=1).mean())})
    return pd.DataFrame(rows)


def s4_missing(df):
    if "cindex_no_wsi" not in df:
        return pd.DataFrame()
    d = df[df.cindex_no_wsi.notna()]
    return d.groupby(["config_id", "cohort"])[["cindex", "cindex_no_wsi", "cindex_no_rna"]].agg(["mean", "count"]) \
        .pipe(lambda t: t.set_axis([f"{a}_{b}" for a, b in t.columns], axis=1)).reset_index()


def external(results_root):
    rows = []
    for d in sorted(glob.glob(os.path.join(results_root, "external_scores", "*", "*"))):
        recs = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(d, "seed*", "metrics.json")))]
        preds = [pd.read_csv(p).set_index("case_id") for p in sorted(glob.glob(os.path.join(d, "seed*", "predictions.csv")))]
        if not recs:
            continue
        risk = sum(p["risk"].rank(pct=True) for p in preds) / len(preds)
        lo, hi = bootstrap_cindex(preds[0]["time"].values, preds[0]["event"].values, risk.loc[preds[0].index].values)
        from survext.eval.metrics import harrell_cindex
        rows.append({"config_id": recs[0]["config_id"], "test": os.path.basename(d), "seeds": len(recs),
                     "n": recs[0]["n_cptac"], "events": recs[0]["n_cptac_events"],
                     "cindex_seed_mean": np.mean([r["cindex"] for r in recs]),
                     "cindex_ensemble": harrell_cindex(preds[0]["time"].values, preds[0]["event"].values,
                                                       risk.loc[preds[0].index].values),
                     "ci_low": lo, "ci_high": hi})
    return pd.DataFrame(rows)


def to_markdown(df: pd.DataFrame) -> str:
    if df.empty:
        return "(no rows)\n"
    fmt = lambda v: f"{v:.3f}" if isinstance(v, (float, np.floating)) and not np.isnan(v) else ("" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v))
    lines = ["| " + " | ".join(df.columns) + " |", "|" + "---|" * len(df.columns)]
    lines += ["| " + " | ".join(fmt(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    df = load_runs(a.results_root)
    df.to_csv(os.path.join(a.out, "all_runs.csv"), index=False)
    tables = {"main_table": main_table(df), "s3_variance": s3_variance(df), "s4_missing": s4_missing(df),
              "external": external(a.results_root)}
    md = []
    for name, t in tables.items():
        t.to_csv(os.path.join(a.out, f"{name}.csv"), index=False)
        md.append(f"## {name}\n\n{to_markdown(t)}")
    with open(os.path.join(a.out, "tables.md"), "w") as f:
        f.write("\n".join(md))
    print(f"{len(df)} runs; tables -> {a.out}")
    print(tables["main_table"][["config_id", "cohort", "runs", "cindex_mean", "ci_low", "ci_high", "delta", "folds_won",
                                "p_folds"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
