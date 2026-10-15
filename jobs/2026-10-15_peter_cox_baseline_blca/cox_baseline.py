"""Worked example for jobs/ -- see config.yaml in this folder for what/why.

Fits a Cox proportional-hazards baseline (age, is_female, stage) on one cohort's
existing clinical + metadata CSVs, as a non-deep-learning reference point.
Run from the repo root:
    python jobs/2026-10-15_peter_cox_baseline_blca/cox_baseline.py --study blca
Needs pandas + scikit-survival (both available via `source scripts/narval/env.sh`,
or scripts/narval/requirements-local.txt off-cluster).
"""
import argparse
import os

import pandas as pd
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import concordance_index_censored


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--study", default="blca", help="cohort code, e.g. blca (lowercase)")
    p.add_argument("--label_col", default="survival_months_dss")
    p.add_argument("--censorship_col", default="censorship_dss")
    args = p.parse_args()

    meta = pd.read_csv(f"datasets_csv/metadata/tcga_{args.study}.csv")
    clinical = pd.read_csv(f"datasets_csv/clinical_data/tcga_{args.study}_clinical.csv")

    # one row per patient: metadata already has age/is_female; clinical adds stage
    patients = meta.drop_duplicates("case_id")[
        ["case_id", "age", "is_female", args.label_col, args.censorship_col]
    ].merge(clinical[["case_id", "stage"]], on="case_id", how="inner")
    patients = patients.dropna(subset=["age", "is_female", args.label_col, args.censorship_col, "stage"])

    X = pd.get_dummies(patients[["age", "is_female", "stage"]], columns=["stage"], drop_first=True)
    # censorship = 1 - event (repo convention): event occurred <=> censorship == 0
    event = patients[args.censorship_col].astype(int) == 0
    y = pd.DataFrame({"event": event.to_numpy(), "time": patients[args.label_col].to_numpy()})
    y_struct = y.to_records(index=False)
    y_struct.dtype.names = ("event", "time")

    model = CoxPHSurvivalAnalysis()
    model.fit(X.to_numpy(dtype=float), y_struct)
    risk = model.predict(X.to_numpy(dtype=float))
    c_index = concordance_index_censored(y["event"].to_numpy(), y["time"].to_numpy(), risk)[0]

    out_dir = os.path.join(os.path.dirname(__file__), "results")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"cox_summary_{args.study}.csv")
    pd.DataFrame([{
        "study": args.study, "n_patients": len(patients), "n_events": int(event.sum()),
        "label_col": args.label_col, "c_index": round(c_index, 4),
    }]).to_csv(out_path, index=False)
    print(f"{args.study}: n={len(patients)}, events={int(event.sum())}, c-index={c_index:.4f} -> {out_path}")


if __name__ == "__main__":
    main()
