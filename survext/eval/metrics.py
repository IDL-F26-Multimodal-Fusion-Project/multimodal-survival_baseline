"""The one evaluation module every survext run uses (c-index, IPCW c-index, IBS).

IBS follows main.py: the model's survival at the end of each bin is scored at
[earliest test time, bin edge 1, bin edge 2, last time], with the last time capped at
the 80th percentile of training follow-up (beyond it too few patients remain and the
censoring weights blow up). Edges here are the per-fold edges.
"""
from __future__ import annotations

import numpy as np
import torch
from sksurv.metrics import concordance_index_censored, concordance_index_ipcw, integrated_brier_score
from sksurv.util import Surv


def hazards_to_survival(logits: torch.Tensor):
    """logits [n, K] -> (risk [n], survival S [n, K]) exactly as main.py."""
    h = torch.sigmoid(logits)
    S = torch.cumprod(1 - h, dim=1)
    risk = -S.sum(dim=1)
    return risk.detach().cpu().numpy(), S.detach().cpu().numpy()


def harrell_cindex(time, event, risk) -> float:
    return float(concordance_index_censored(np.asarray(event).astype(bool), np.asarray(time),
                                            np.asarray(risk), tied_tol=1e-08)[0])


def ipcw_cindex(train_time, train_event, time, event, risk) -> float:
    tr = Surv.from_arrays(event=np.asarray(train_event).astype(bool), time=np.asarray(train_time))
    te = Surv.from_arrays(event=np.asarray(event).astype(bool), time=np.asarray(time))
    # test times beyond the training follow-up break the censoring estimate: truncate there
    tau = float(np.max(train_time)) - 1e-4
    return float(concordance_index_ipcw(tr, te, estimate=np.asarray(risk), tau=tau)[0])


def eval_times(train_time, time, bin_edges) -> np.ndarray:
    time = np.asarray(time, dtype=float)
    t_cap = max(np.quantile(train_time, 0.8), bin_edges[2] + 1e-4)
    return np.array([time.min() + 1e-4, bin_edges[1], bin_edges[2], min(time.max() - 1e-4, t_cap)])


def ibs(train_time, train_event, time, event, S, bin_edges) -> float:
    tr = Surv.from_arrays(event=np.asarray(train_event).astype(bool), time=np.asarray(train_time))
    te = Surv.from_arrays(event=np.asarray(event).astype(bool), time=np.asarray(time))
    t = eval_times(train_time, time, bin_edges)
    if not np.all(np.diff(t) > 0):
        return float("nan")
    return float(integrated_brier_score(tr, te, np.asarray(S), t))


def evaluate(train_time, train_event, time, event, risk, S, bin_edges) -> dict:
    """All metrics for one test fold. A metric that cannot be computed is NaN (reported,
    never silently replaced by 0 as main.py does)."""
    out = {"n": int(len(time)), "n_events": int(np.sum(event))}
    out["cindex"] = harrell_cindex(time, event, risk)
    for name, fn in (("cindex_ipcw", lambda: ipcw_cindex(train_time, train_event, time, event, risk)),
                     ("ibs", lambda: ibs(train_time, train_event, time, event, S, bin_edges))):
        try:
            out[name] = fn()
        except Exception as e:  # noqa: BLE001 - record why, keep going
            out[name] = float("nan")
            out[f"{name}_error"] = str(e)[:200]
    return out
