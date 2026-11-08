"""B1 / B2 Cox baselines on the same patients, folds and metrics as every survext run.

  B1   clinical Cox (CoxPH, small ridge): age (training-fold median imputation, scaled),
       stage and grade one-hot with "unknown" as its own level; constant columns dropped
       (LUAD has no grade, UCEC is all female).
  B2   elastic-net Cox (Coxnet) on the full RNA matrix (log2 TPM + 1, genes z-scored on the
       training fold; genes with zero training variance dropped).
  B2h  the same on the 4,241 Hallmark genes the SNN (B3) sees.
For B2/B2h, l1_ratio and the penalty are chosen by 3-fold cross-validation inside the
training fold with whole hospitals held out (never the test fold), by Harrell's c-index.

Both are deterministic, so only seed 1 is written. Records go to
$RESULTS_ROOT/survext/<B1|B2|B2h>/<cohort>/seed1/fold<k>/ (metrics.json + predictions.csv),
so survext.eval.collect picks them up.

    python -m survext.baselines.cox --cohort luad --models B1 B2 B2h
"""
from __future__ import annotations

import argparse
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sksurv.linear_model import CoxnetSurvivalAnalysis, CoxPHSurvivalAnalysis
from sksurv.util import Surv

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.data.bins import compute_bin_edges  # noqa: E402
from survext.data.cohort import load_cohort, load_split  # noqa: E402
from survext.eval.metrics import eval_times, evaluate, harrell_cindex  # noqa: E402
from survext.utils.run import git_info, run_dir, write_record  # noqa: E402

FULL_RNA = "/scratch/sadeniji/idl_exports/v1/rna_full_{cohort}.csv.gz"
L1_RATIOS = (0.1, 0.5, 0.9)


def clinical_matrix(pts: pd.DataFrame, train_ids: list, variables=("age", "stage", "grade")) -> pd.DataFrame:
    age = pts["age"].astype(float)
    med = age.loc[train_ids].median()
    age = age.fillna(med)
    mu, sd = age.loc[train_ids].mean(), age.loc[train_ids].std() or 1.0
    X = pd.DataFrame({"age": (age - mu) / sd}, index=pts.index)
    if "age" not in variables:
        X = X.drop(columns="age")
    for col in [c for c in ("stage", "grade") if c in variables]:
        d = pd.get_dummies(pts[col].astype(int), prefix=col, dtype=float)
        X = X.join(d.drop(columns=d.columns[0]) if d.shape[1] > 1 else d.iloc[:, :0])
    keep = X.loc[train_ids].std() > 0
    return X.loc[:, keep]


def load_full_rna(cohort: str, index) -> pd.DataFrame:
    rna = pd.read_csv(FULL_RNA.format(cohort=cohort), index_col=0)
    rna = rna[~rna.index.duplicated(keep="first")]
    if not set(index) <= set(rna.index):  # stored genes x patients
        rna = rna.T
    rna = rna.loc[list(index)].astype(float)
    return np.log2(rna + 1.0) if rna.values.max() > 100 else rna


def zscore(X: pd.DataFrame, train_ids: list) -> pd.DataFrame:
    mu, sd = X.loc[train_ids].mean(), X.loc[train_ids].std()
    keep = sd > 1e-8
    return (X.loc[:, keep] - mu[keep]) / sd[keep]


def fit_coxnet(X: np.ndarray, y, groups: np.ndarray):
    """Pick (l1_ratio, alpha) by hospital-grouped 3-fold CV inside the training fold, then
    refit along the penalty path down to that alpha (a single-alpha fit has no warm start
    and can diverge). Returns (model, alpha); predict with model.predict(X, alpha=alpha)."""
    best = (-1.0, None, None, None)
    for l1 in L1_RATIOS:
        path = CoxnetSurvivalAnalysis(l1_ratio=l1, alpha_min_ratio=0.01, n_alphas=30).fit(X, y)
        alphas = path.alphas_
        scores = np.zeros(len(alphas))
        for tr, va in GroupKFold(n_splits=3).split(X, groups=groups):
            m = CoxnetSurvivalAnalysis(l1_ratio=l1, alphas=alphas, fit_baseline_model=False).fit(X[tr], y[tr])
            for k, a in enumerate(alphas):
                try:
                    scores[k] += harrell_cindex(y["time"][va], y["event"][va], m.predict(X[va], alpha=a)) / 3
                except ValueError:  # no comparable pairs in this inner fold
                    scores[k] += 0.5 / 3
        k = int(np.argmax(scores))
        if scores[k] > best[0]:
            best = (scores[k], l1, alphas, k)
    _, l1, alphas, k = best
    for kk in range(k, -1, -1):  # if the refit diverges, step back to a larger penalty
        try:
            model = CoxnetSurvivalAnalysis(l1_ratio=l1, alphas=alphas[:kk + 1], fit_baseline_model=True).fit(X, y)
            return model, float(alphas[kk])
        except ArithmeticError:
            continue
    raise ArithmeticError("Coxnet refit diverged at every alpha")


def run_fold(model_id: str, cohort: str, coh, X_all: pd.DataFrame, fold: int, results_root: str,
             split_kind: str = "5foldcv") -> dict:
    t0 = time.time()
    pts = coh.patients
    tr, te = load_split(f"splits/{split_kind}/tcga_{cohort}", fold, REPO)
    tr = [c for c in tr if c in pts.index]
    te = [c for c in te if c in pts.index]
    X = (clinical_matrix(pts, tr) if model_id == "B1" else
         clinical_matrix(pts, tr, ("age", "grade")) if model_id == "B1ns" else zscore(X_all, tr))
    y_tr = Surv.from_arrays(event=pts.loc[tr, "event"].astype(bool).values, time=pts.loc[tr, "time"].values)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if model_id in ("B1", "B1ns"):
            model = CoxPHSurvivalAnalysis(alpha=0.01).fit(X.loc[tr].values, y_tr)
            extra = {"n_features": X.shape[1], "features": list(X.columns)}
        else:
            model, alpha = fit_coxnet(X.loc[tr].values, y_tr, pts.loc[tr, "site"].values)
            extra = {"n_features": X.shape[1], "n_nonzero": int((model.coef_[:, -1] != 0).sum()),
                     "l1_ratio": float(model.l1_ratio), "alpha": alpha}
    pkw = {} if model_id in ("B1", "B1ns") else {"alpha": alpha}
    risk = model.predict(X.loc[te].values, **pkw)
    edges = compute_bin_edges(pts.loc[tr, "time"], pts.loc[tr, "event"], 4)
    t_eval = eval_times(pts.loc[tr, "time"].values, pts.loc[te, "time"].values, edges)
    S = np.stack([fn(np.clip(t_eval, fn.x[0], fn.x[-1])) for fn in model.predict_survival_function(X.loc[te].values, **pkw)])
    metrics = evaluate(pts.loc[tr, "time"].values, pts.loc[tr, "event"].values,
                       pts.loc[te, "time"].values, pts.loc[te, "event"].values, risk, S, edges)
    cid = model_id if split_kind == "5foldcv" else f"S1_{model_id}"  # S1: random folds
    cfg = {"config_id": cid, "model": "cox_" + ("clinical" if model_id in ("B1", "B1ns") else "elasticnet")}
    d = run_dir(results_root, cfg, cohort, 1, fold)
    pd.DataFrame({"case_id": te, "time": pts.loc[te, "time"].values, "event": pts.loc[te, "event"].values,
                  "risk": risk}).to_csv(os.path.join(d, "predictions.csv"), index=False)
    rec = {**cfg, "cohort": cohort, "fold": fold, "seed": 1, **metrics, "n_train": len(tr), "n_test": len(te),
           "minutes": round((time.time() - t0) / 60, 2), **extra, **git_info(REPO),
           "config": {**cfg, "split_dir": f"splits/{split_kind}/tcga_{cohort}"}}
    write_record(d, rec)
    print({k: rec[k] for k in ("config_id", "cohort", "fold", "cindex", "cindex_ipcw", "ibs")}, flush=True)
    return rec


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cohort", required=True, choices=["luad", "kirc", "ucec"])
    ap.add_argument("--models", nargs="+", default=["B1", "B2", "B2h"], choices=["B1", "B2", "B2h", "B1ns"])
    ap.add_argument("--folds", nargs="+", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--random_folds", action="store_true", help="S1: random folds; records as S1_<model>")
    a = ap.parse_args(argv)
    os.chdir(REPO)
    coh = load_cohort(a.cohort, REPO)
    kind = "5foldcv_random" if a.random_folds else "5foldcv"
    for m in a.models:
        X_all = None
        if m == "B2":
            X_all = load_full_rna(a.cohort, coh.patients.index)
        elif m == "B2h":
            X_all = coh.rna.astype(float)
        for k in a.folds:
            run_fold(m, a.cohort, coh, X_all, k, a.results_root, kind)


if __name__ == "__main__":
    main()
