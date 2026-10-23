"""Collect the SurvPath Table 1 reproduction (BLCA, BRCA, COADREAD, HNSC, STAD) and compare
it with the paper.

Each fold is a separate main.py run (jobs/2026-10-23_samuel_survpath_repro/run.sh), so each
writes its own summary_partial_<i>_<i+1>.csv under
results/repro_survpath/<cohort>/fold_<i>/<exp code>/. This script finds them, prints per
cohort the per-fold c-index and integrated Brier score (IBS), mean +- sd across folds, the
paper's SurvPath c-index and our difference, then the overall mean over the cohorts that
have all five folds. Metrics are main.py's: final epoch, validation fold.

IBS of exactly 0 is reported as missing: core_utils._calculate_metrics returns 0. when
sksurv raises.

Usage (repo root):
    python scripts/collect_repro.py
    python scripts/collect_repro.py --markdown    # also print a markdown table for the docs
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

COHORTS = ["blca", "brca", "coadread", "hnsc", "stad"]

# SurvPath (Jaume et al., CVPR 2024) Table 1, c-index mean +- sd over 5 folds
PAPER_SURVPATH = {"blca": (0.625, 0.056), "brca": (0.655, 0.089), "coadread": (0.673, 0.170),
                  "hnsc": (0.600, 0.061), "stad": (0.592, 0.047)}
PAPER_SURVPATH_OVERALL = 0.629


def read_cohort(run_dir):
    """One row per fold found under run_dir/fold_*/, columns fold, val_cindex, val_IBS, source."""
    frames = []
    for path in sorted(glob.glob(os.path.join(run_dir, "fold_*", "**", "summary*.csv"), recursive=True)):
        df = pd.read_csv(path, index_col=0)
        df["source"] = os.path.relpath(path, run_dir)
        frames.append(df)
    if not frames:
        return None
    res = pd.concat(frames, ignore_index=True).rename(columns={"folds": "fold"})
    dup = res.fold[res.fold.duplicated()].tolist()
    if dup:
        raise SystemExit(f"{run_dir}: fold(s) {dup} have more than one summary file:\n{res[['fold', 'source']]}")
    res["val_IBS"] = res["val_IBS"].replace(0.0, np.nan)  # exactly 0 = metric failed
    return res.sort_values("fold").reset_index(drop=True)


def fmt(m, s):
    return "n/a" if pd.isna(m) else f"{m:.3f} ± {s:.3f}"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results_root", default="results/repro_survpath")
    p.add_argument("--markdown", action="store_true", help="also print a markdown comparison table")
    args = p.parse_args()

    rows, all_folds = [], []
    for c in COHORTS:
        res = read_cohort(os.path.join(args.results_root, c))
        if res is None:
            print(f"== {c.upper()}: no results yet\n")
            continue
        res.insert(0, "cohort", c)
        all_folds.append(res)
        print(f"== {c.upper()}")
        print(res[["fold", "val_cindex", "val_IBS"]].to_string(index=False, float_format=lambda x: f"{x:.4f}"))
        n_ibs_missing = int(res.val_IBS.isna().sum())
        if n_ibs_missing:
            bad = res.fold[res.val_IBS.isna()].tolist()
            print(f"WARNING: IBS exactly 0 (missing) for fold(s) {bad}")
        missing = sorted(set(range(5)) - set(res.fold))
        if missing:
            print(f"WARNING: no results for fold(s) {missing}")
        cm, cs = res.val_cindex.mean(), res.val_cindex.std(ddof=1)
        im, isd = res.val_IBS.mean(), res.val_IBS.std(ddof=1)
        pm, ps = PAPER_SURVPATH[c]
        print(f"c-index {fmt(cm, cs)} (n={len(res)})   IBS {fmt(im, isd)} (n={res.val_IBS.notna().sum()})   "
              f"paper {pm:.3f} ± {ps:.3f}   diff {cm - pm:+.3f}\n")
        rows.append(dict(cohort=c.upper(), folds=len(res), cindex_mean=cm, cindex_sd=cs, ibs_mean=im, ibs_sd=isd,
                         ibs_missing=n_ibs_missing, paper_cindex_mean=pm, paper_cindex_sd=ps, diff=cm - pm))

    if not rows:
        raise SystemExit(f"no summary*.csv found under {args.results_root}/<cohort>/fold_*")
    table = pd.DataFrame(rows)
    complete = table[table.folds == 5]
    print("== Overall (cohorts with all 5 folds: "
          f"{', '.join(complete.cohort) if len(complete) else 'none'})")
    if len(complete):
        ours = complete.cindex_mean.mean()
        paper = complete.paper_cindex_mean.mean()
        print(f"ours {ours:.3f}   paper (same cohorts) {paper:.3f}   diff {ours - paper:+.3f}   "
              f"paper (all 5 cohorts) {PAPER_SURVPATH_OVERALL:.3f}")

    out_dir = args.results_root
    pd.concat(all_folds, ignore_index=True).to_csv(os.path.join(out_dir, "folds_all.csv"), index=False)
    table.to_csv(os.path.join(out_dir, "summary_vs_paper.csv"), index=False)
    print(f"\nwrote {out_dir}/folds_all.csv and {out_dir}/summary_vs_paper.csv")

    if args.markdown:
        print("\n| Cohort | Folds | Our c-index | Paper c-index | Diff | Our IBS |")
        print("|---|---|---|---|---|---|")
        for r in rows:
            ibs = fmt(r["ibs_mean"], r["ibs_sd"]) + (f" ({r['ibs_missing']} missing)" if r["ibs_missing"] else "")
            print(f"| {r['cohort']} | {r['folds']} | {fmt(r['cindex_mean'], r['cindex_sd'])} | "
                  f"{r['paper_cindex_mean']:.3f} ± {r['paper_cindex_sd']:.3f} | {r['diff']:+.3f} | {ibs} |")
        if len(complete):
            print(f"| Overall ({len(complete)} cohorts) | | {ours:.3f} | {paper:.3f} | {ours - paper:+.3f} | |")


if __name__ == "__main__":
    main()
