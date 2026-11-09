"""S5 calibration and the report figures, from saved predictions (no retraining).

    python -m survext.analysis.figures --out baseline_results/final --configs R0 B3 B4 E1.2 F

S5 calibration: each test patient's predicted survival at 12, 24 and 36 months, read off the
model's discrete survival curve (S_k = survival at the end of bin k, linearly interpolated
between the fold's bin edges; S = 1 at time 0; beyond the last finite edge the curve is held
at its last finite value). Within each seed, test patients from all 5 folds are pooled,
split into risk tertiles at each time, and the mean predicted survival is compared with the
Kaplan-Meier survival observed in that tertile. Reported per config and cohort: mean absolute
calibration error (mean over seeds, tertiles and the three times) and the numbers per tertile.

Figures (PNG):
  forest_<cohort>.png  c-index difference vs R0 per config (mean over fold means) with a
                       fold-bootstrap 95% CI, from tables.main_table
  km_<config>_<cohort>.png  Kaplan-Meier curves of test patients split at the median predicted
                       risk (pooled over folds, seed 1), with the log-rank p-value
  calibration_<cohort>.png  predicted vs observed survival per tertile at 12/24/36 months
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sksurv.compare import compare_survival  # noqa: E402
from sksurv.nonparametric import kaplan_meier_estimator  # noqa: E402
from sksurv.util import Surv  # noqa: E402

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.analysis.tables import load_runs, main_table  # noqa: E402

TIMES = (12.0, 24.0, 36.0)


def survival_at(S: np.ndarray, edges, t: float) -> np.ndarray:
    """S [n, K] (survival at the end of each bin) -> survival at time t, per patient."""
    finite = [e for e in edges[1:] if np.isfinite(e)]           # end points of bins 0..K-2
    xs = np.array([0.0] + finite)
    ys = np.concatenate([np.ones((S.shape[0], 1)), S[:, :len(finite)]], axis=1)
    return np.array([np.interp(t, xs, y) for y in ys])


def km_at(time, event, t):
    if len(time) == 0:
        return np.nan
    x, y = kaplan_meier_estimator(np.asarray(event).astype(bool), np.asarray(time))
    return float(y[x <= t][-1]) if np.any(x <= t) else 1.0


def pooled_predictions(results_root, cfg, cohort, seed):
    out = []
    for p in sorted(glob.glob(os.path.join(results_root, "survext", cfg, cohort, f"seed{seed}", "fold*", "predictions.csv"))):
        pred = pd.read_csv(p)
        with open(os.path.join(os.path.dirname(p), "metrics.json")) as f:
            pred["edges"] = [json.load(f)["bin_edges"]] * len(pred)
        out.append(pred)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def calibration(results_root, cfg, cohort):
    rows = []
    for seed in (1, 2, 3):
        pred = pooled_predictions(results_root, cfg, cohort, seed)
        if pred.empty or "S0" not in pred:
            continue
        S = pred[[c for c in pred.columns if c.startswith("S") and c[1:].isdigit()]].values
        for t in TIMES:
            surv = np.concatenate([survival_at(S[i:i + 1], e, t) for i, e in enumerate(pred["edges"])])
            groups = pd.qcut(pd.Series(surv).rank(method="first"), 3, labels=["high risk", "mid", "low risk"])
            for g in groups.cat.categories:
                m = (groups == g).values
                rows.append({"config_id": cfg, "cohort": cohort, "seed": seed, "time": t, "tertile": g,
                             "predicted": float(surv[m].mean()),
                             "observed_km": km_at(pred["time"].values[m], pred["event"].values[m], t)})
    return pd.DataFrame(rows)


def km_figure(results_root, cfg, cohort, out):
    pred = pooled_predictions(results_root, cfg, cohort, 1)
    if pred.empty:
        return None
    high = (pred["risk"] > pred["risk"].median()).values
    y = Surv.from_arrays(event=pred["event"].astype(bool).values, time=pred["time"].values)
    _, p = compare_survival(y, high.astype(int))
    fig, ax = plt.subplots(figsize=(4.5, 3.4))
    for lab, m, col in (("low predicted risk", ~high, "#1f77b4"), ("high predicted risk", high, "#d62728")):
        x, s = kaplan_meier_estimator(pred["event"].values[m].astype(bool), pred["time"].values[m])
        ax.step(x, s, where="post", label=f"{lab} (n={int(m.sum())})", color=col)
    ax.set(xlabel="months", ylabel="overall survival", ylim=(0, 1.02),
           title=f"{cfg} {cohort.upper()} (test folds, seed 1), log-rank p={p:.2g}")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"km_{cfg}_{cohort}.png"), dpi=150)
    plt.close(fig)
    return p


def forest(table: pd.DataFrame, cohort: str, out: str):
    t = table[(table.cohort == cohort) & table.get("ref", pd.Series(dtype=str)).eq("R0")].copy()
    if t.empty:
        return
    r0 = table[(table.config_id == "R0") & (table.cohort == cohort)]
    shift = float(r0["cindex_mean"].iloc[0]) if len(r0) else 0.0
    t = t.sort_values("delta")
    fig, ax = plt.subplots(figsize=(5, 0.28 * len(t) + 1))
    y = np.arange(len(t))
    ax.errorbar(t["delta"], y, xerr=[t["delta"] - (t["ci_low"] - shift), (t["ci_high"] - shift) - t["delta"]],
                fmt="o", color="#333", ecolor="#999", capsize=2, ms=4)
    ax.axvline(0, color="#d62728", lw=1)
    ax.set_yticks(y, [f"{c} ({r})" for c, r in zip(t["config_id"], t["runs"])], fontsize=7)
    ax.set_xlabel(f"c-index minus R0, {cohort.upper()} (95% fold-bootstrap CI)")
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"forest_{cohort}.png"), dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--configs", nargs="+", default=["R0", "B3", "B4"])
    ap.add_argument("--cohorts", nargs="+", default=["luad", "kirc", "ucec"])
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    table = main_table(load_runs(a.results_root))
    cal, km = [], []
    for coh in a.cohorts:
        forest(table, coh, a.out)
        for cfg in a.configs:
            c = calibration(a.results_root, cfg, coh)
            if not c.empty:
                cal.append(c)
            p = km_figure(a.results_root, cfg, coh, a.out)
            if p is not None:
                km.append({"config_id": cfg, "cohort": coh, "logrank_p_seed1": p})
    if cal:
        cal = pd.concat(cal)
        cal.to_csv(os.path.join(a.out, "s5_calibration_detail.csv"), index=False)
        summ = cal.assign(abs_err=(cal.predicted - cal.observed_km).abs()) \
            .groupby(["config_id", "cohort"]).abs_err.mean().reset_index(name="mean_abs_calibration_error")
        summ.to_csv(os.path.join(a.out, "s5_calibration.csv"), index=False)
        print(summ.round(3).to_string(index=False))
        for coh in cal.cohort.unique():
            d = cal[cal.cohort == coh].groupby(["config_id", "time", "tertile"], observed=True)[["predicted", "observed_km"]].mean().reset_index()
            fig, axes = plt.subplots(1, len(TIMES), figsize=(3.2 * len(TIMES), 3.2), sharey=True)
            for ax, t in zip(axes, TIMES):
                for cfg, g in d[d.time == t].groupby("config_id"):
                    ax.plot(g.predicted, g.observed_km, "o-", label=cfg, ms=4)
                ax.plot([0, 1], [0, 1], color="#999", lw=0.8, ls="--")
                ax.set(title=f"{int(t)} months", xlabel="predicted survival", xlim=(0, 1), ylim=(0, 1))
            axes[0].set_ylabel("observed (Kaplan-Meier)")
            axes[-1].legend(frameon=False, fontsize=7)
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, f"calibration_{coh}.png"), dpi=150)
            plt.close(fig)
    pd.DataFrame(km).to_csv(os.path.join(a.out, "km_logrank.csv"), index=False)


if __name__ == "__main__":
    main()
