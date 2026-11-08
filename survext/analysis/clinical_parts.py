"""Exploratory: how much of clinical Cox's c-index comes from age vs stage, under OS and DSS.

    python -m survext.analysis.clinical_parts --out <dir>

For each cohort, on the patients with disease-specific survival recorded (so OS and DSS use the
same patients), fit Cox proportional hazards (alpha 0.01, as B1) on the hospital-held-out folds with
four variable sets: stage, age, age + stage, age + stage + grade (grade dropped where constant, e.g.
LUAD). Writes clinical_parts.csv (per endpoint, variable set, cohort, fold) and
clinical_parts_summary.csv (mean c-index over folds).
If age carries much more under OS than under DSS, part of clinical Cox's lead under OS comes from
predicting deaths from other causes; if stage alone matches the full model under both, it does not.
"""
from __future__ import annotations

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.baselines.cox import clinical_matrix  # noqa: E402
from survext.data.cohort import load_cohort, load_split  # noqa: E402
from survext.eval.metrics import harrell_cindex  # noqa: E402

ENDPOINTS = {"OS": ("survival_months", "censorship"), "DSS": ("survival_months_dss", "censorship_dss")}
VARSETS = {"stage": ["stage"], "age": ["age"], "age+stage": ["age", "stage"], "age+stage+grade": ["age", "stage", "grade"]}


def design(pts, train_ids, cols):
    X = clinical_matrix(pts.assign(**{c: (pts[c] if c in cols else 4 if c != "age" else 0.0)
                                      for c in ("age", "stage", "grade")}), train_ids)
    keep = [c for c in X.columns if any(c == v or c.startswith(v + "_") for v in cols)]
    return X[keep]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.chdir(REPO)
    rows = []
    for c in ("luad", "kirc", "ucec"):
        dss = load_cohort(c, REPO, *ENDPOINTS["DSS"]).patients
        common = dss.index[dss["time"].notna() & dss["censor"].notna()]
        for ep, (lab, cen) in ENDPOINTS.items():
            pts = load_cohort(c, REPO, lab, cen).patients.loc[common]
            for k in range(5):
                tr, te = load_split(f"splits/5foldcv/tcga_{c}", k, REPO)
                tr = [x for x in tr if x in pts.index]
                te = [x for x in te if x in pts.index]
                y = Surv.from_arrays(event=pts.loc[tr, "event"].astype(bool).values, time=pts.loc[tr, "time"].values)
                for name, cols in VARSETS.items():
                    X = design(pts, tr, cols)
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        m = CoxPHSurvivalAnalysis(alpha=0.01).fit(X.loc[tr].values, y)
                    ci = harrell_cindex(pts.loc[te, "time"].values, pts.loc[te, "event"].values, m.predict(X.loc[te].values))
                    rows.append({"endpoint": ep, "variables": name, "cohort": c, "fold": k, "cindex": ci,
                                 "n_patients": len(common), "n_events": int(pts["event"].sum()), "n_features": X.shape[1]})
            print(c, ep, "done", flush=True)
    os.makedirs(a.out, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(a.out, "clinical_parts.csv"), index=False)
    s = df.groupby(["endpoint", "cohort", "variables"]).agg(cindex=("cindex", "mean"), n_patients=("n_patients", "first"),
                                                           n_events=("n_events", "first")).reset_index()
    s.to_csv(os.path.join(a.out, "clinical_parts_summary.csv"), index=False)
    print(s.pivot_table(index=["cohort", "variables"], columns="endpoint", values="cindex").round(3).to_string())


if __name__ == "__main__":
    main()
