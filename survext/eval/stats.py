"""Summaries and paired comparisons over the per-run result rows."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from .metrics import harrell_cindex


def summarise(df: pd.DataFrame, metrics=("cindex", "cindex_ipcw", "ibs")) -> pd.DataFrame:
    """Mean ± std over folds and seeds, per config and cohort."""
    g = df.groupby(["config_id", "cohort"])
    rows = []
    for (cfg, coh), d in g:
        r = {"config_id": cfg, "cohort": coh, "runs": len(d),
             "seeds": d["seed"].nunique(), "folds": d["fold"].nunique()}
        for m in metrics:
            if m in d:
                r[f"{m}_mean"] = d[m].mean()
                r[f"{m}_std"] = d[m].std(ddof=1) if len(d) > 1 else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def paired_compare(df: pd.DataFrame, ref: str, other: str, cohort: str, metric: str = "cindex") -> dict:
    """Pair runs by (fold, seed); Wilcoxon signed-rank on other - ref."""
    a = df[(df.config_id == ref) & (df.cohort == cohort)].set_index(["fold", "seed"])[metric]
    b = df[(df.config_id == other) & (df.cohort == cohort)].set_index(["fold", "seed"])[metric]
    common = a.index.intersection(b.index)
    d = (b.loc[common] - a.loc[common]).dropna()
    out = {"ref": ref, "other": other, "cohort": cohort, "metric": metric, "pairs": len(d),
           "delta_mean": float(d.mean()) if len(d) else np.nan,
           "delta_std": float(d.std(ddof=1)) if len(d) > 1 else np.nan}
    if len(d) >= 5 and np.any(d != 0):
        out["wilcoxon_p"] = float(wilcoxon(d).pvalue)
    else:
        out["wilcoxon_p"] = np.nan
    return out


def bootstrap_cindex(time, event, risk, n: int = 1000, seed: int = 0) -> tuple:
    """95% bootstrap interval for Harrell's c-index on pooled predictions."""
    rng = np.random.default_rng(seed)
    time, event, risk = map(np.asarray, (time, event, risk))
    vals = []
    for _ in range(n):
        i = rng.integers(0, len(time), len(time))
        if event[i].sum() == 0:
            continue
        vals.append(harrell_cindex(time[i], event[i], risk[i]))
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))
