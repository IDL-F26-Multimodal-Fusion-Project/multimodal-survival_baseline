"""S6: how well does a slide (or RNA) predict the hospital it came from?

Logistic regression on the mean-pooled slide embedding (survext.analysis.pool_slides) or
on the patient's Hallmark RNA, 5-fold cross-validation grouped by patient (a patient's
slides stay together), hospitals with fewer than MIN_SLIDES samples merged into "other".
Reported: accuracy, balanced accuracy, and the majority-class / chance baselines.
High accuracy from slides (and lower from RNA) is the evidence that slide features carry
hospital signal, which hospital-held-out folds are designed to remove.

    python -m survext.analysis.site_probe --out $RESULTS_ROOT/s6
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.data.cohort import load_cohort  # noqa: E402

MIN_SLIDES = 10


def probe(X: np.ndarray, site: np.ndarray, groups: np.ndarray, seed: int = 1) -> dict:
    counts = pd.Series(site).value_counts()
    y = np.where(pd.Series(site).map(counts).values >= MIN_SLIDES, site, "other")
    pred = np.empty(len(y), dtype=object)
    for tr, te in StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=seed).split(X, y, groups):
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=3000))
        clf.fit(X[tr], y[tr])
        pred[te] = clf.predict(X[te])
    maj = pd.Series(y).value_counts(normalize=True).iloc[0]
    return {"n": len(y), "n_classes": int(pd.Series(y).nunique()), "accuracy": accuracy_score(y, pred),
            "balanced_accuracy": balanced_accuracy_score(y, pred), "majority_baseline": float(maj),
            "chance_balanced": 1.0 / pd.Series(y).nunique()}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohorts", nargs="+", default=["luad", "kirc", "ucec"])
    ap.add_argument("--encoders", nargs="+", default=["uni"])
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    rows = []
    for c in a.cohorts:
        coh = load_cohort(c, REPO)
        for enc in a.encoders:
            path = os.path.join(a.results_root, "pooled", f"{enc}_{c}.csv.gz")
            if not os.path.exists(path):
                continue
            df = pd.read_csv(path)
            X = df.filter(regex=r"^f\d+$").values
            rows.append({"cohort": c, "input": f"slide_{enc}", **probe(X, df.site.astype(str).values, df.case_id.values)})
        # RNA control: one row per patient, same hospitals
        rna = coh.rna.loc[coh.patients.index]
        rows.append({"cohort": c, "input": "rna_hallmarks",
                     **probe(rna.values, coh.patients.site.astype(str).values, coh.patients.index.values)})
        print(rows[-2:], flush=True)
    os.makedirs(a.out, exist_ok=True)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(a.out, "s6_site_probe.csv"), index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
